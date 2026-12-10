#!/usr/bin/env python3
"""Standalone test for the intergenic-gap rescan in mitfi.

A tRNA that MiTFi does not report over the whole molecule can still be found in
an isolated window: the reporting floor competes with every other hit on the
molecule. In the stingless bee read-backbone contig the tRNA-Leu1 scores 12.52
against the curated molecule's 13.10, does not make the whole-molecule output,
and a 211 nt window around it has MiTFi call it at the same 62 nt as the manual
curation. That was the 22nd tRNA.

MiTFi itself is not run here. On a synthetic molecule it would report nothing,
because random sequence has no tRNA structure, so _run_mitfi is replaced by a
stub returning known hits per FASTA. What is under test is everything around the
MiTFi call: which gaps get scanned, how window coordinates come back to the
molecule, which hits are kept, and the isoacceptor key that decides coverage.
"""

import random
import sys
import tempfile
from pathlib import Path

from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

sys.path.insert(0, str(Path(__file__).parent.parent))
from mitocurator import mitfi

CODE = 5
rng  = random.Random(7)

# Molecule layout, 0-based half-open. The nested tRNA-Trp inside CDS2 must not
# split the molecule into two spurious gaps; the 20 nt gap is too short to hold
# a tRNA and must not be scanned.
L        = 2000
CDS1     = (0, 300)
TRN_LEU2 = (310, 375)      # annotated, anticodon taa
CDS2     = (380, 900)
TRN_TRP  = (500, 565)      # inside CDS2
GAP_A    = (900, 1020)     # 120 nt — holds the missing tRNA-Leu1
LEU1     = (920, 982)      # where the stub finds it
CDS3     = (1020, 1500)
GAP_B    = (1500, 1520)    # 20 nt — too short
TRN_PHE  = (1520, 1585)    # annotated, anticodon gaa
GAP_C    = (1585, 1700)    # 115 nt — the stub returns a hit that lands on the flank
CDS4     = (1700, 2000)


def build_record() -> SeqRecord:
    seq = "".join(rng.choices("ATGC", weights=[35, 35, 15, 15], k=L))
    rec = SeqRecord(Seq(seq), id="synth", name="synth", description="synthetic")
    rec.annotations["molecule_type"] = "DNA"

    def feat(span, ftype, name, anticodon=None):
        q = {"gene": [name], "product": [name]}
        if anticodon is not None:
            q["anticodon"] = [anticodon]
        rec.features.append(SeqFeature(
            FeatureLocation(span[0], span[1], strand=1), type=ftype, qualifiers=q))

    feat(CDS1, "CDS", "COX1")
    feat(TRN_LEU2, "tRNA", "tRNA-Leu2", "taa")
    feat(CDS2, "CDS", "ND5")
    feat(TRN_TRP, "tRNA", "tRNA-Trp", "tca")
    feat(CDS3, "CDS", "ND4")
    feat(TRN_PHE, "tRNA", "tRNA-Phe", "gaa")
    feat(CDS4, "CDS", "CYTB")
    return rec


def hit(start1, end1, aa, anticodon, score=12.5):
    return {"seqid": "w", "start": start1, "end": end1, "score": score,
            "evalue": "1e-3", "anticodon": anticodon, "aa": aa,
            "cm": "Metazoa", "strand": "plus"}


def main() -> int:
    tmp = Path(tempfile.mkdtemp(prefix="mitfi_gap_"))
    rec = build_record()

    fails = []

    def check(label, cond, got):
        print(f"{'OK  ' if cond else 'FAIL'} {label}: {got}")
        if not cond:
            fails.append(label)

    # ── the gaps, before any MiTFi ──────────────────────────────────────────
    gaps = mitfi._intergenic_gaps(rec)
    check("only the gaps that fit a tRNA, and the nested tRNA creates no gap",
          gaps == [GAP_A, GAP_C], gaps)

    # The rRNA end runs into the neighbouring tRNA, leaving 29 nt before the CDS —
    # the trnL1 of the stingless bee read-backbone. With the end discounted, the gap
    # fits a tRNA and contains its midpoint; between two CDS, 29 nt stay too short.
    T = mitfi._RRNA_END_TRIM_NT
    r2 = SeqRecord(Seq("A" * 1500), id="r2")
    for (a, b), ft in [((0, 807), "rRNA"), ((836, 1100), "CDS"),
                       ((1129, 1500), "CDS")]:
        r2.features.append(SeqFeature(FeatureLocation(a, b, strand=1), type=ft))
    g2 = mitfi._intergenic_gaps(r2)
    trn_mid = (770 + 832) // 2
    check("rRNA end discounted: the 29 nt rRNA–CDS gap is kept",
          g2 == [(807 - T, 836)] and g2[0][0] <= trn_mid < g2[0][1], g2)

    # ── the stub, in place of MiTFi ─────────────────────────────────────────
    asked: list[str] = []

    def fake_run(fasta_path, mitfi_jar, genetic_code, raw_out):
        asked.append(Path(fasta_path).name)
        raw_out.write_text("stub\n", encoding="utf-8")
        text = Path(fasta_path).read_text()
        window = len(text.split("\n", 1)[1].replace("\n", ""))
        if window == L:
            # Whole molecule: a new Ile goes in; Leu/taa repeats the annotated one
            # and so does Phe/gaa — neither may go in. The Ile lands inside CDS3 on
            # purpose: a hit landing in a gap would consume it, and the gaps are
            # recomputed after this pass.
            return [hit(1100, 1160, "I", "gat"),
                    hit(320, 380, "L2", "taa"),
                    hit(1521, 1585, "F", "gaa")]
        if window == (GAP_A[1] + mitfi._GAP_FLANK_NT) - (GAP_A[0] - mitfi._GAP_FLANK_NT):
            # Window of gap A: the Leu1 the whole-molecule pass did not report.
            off = GAP_A[0] - mitfi._GAP_FLANK_NT
            return [hit(LEU1[0] + 1 - off, LEU1[1] - off, "L1", "tag")]
        # Window of gap C: a hit that lands on the flank, over the already annotated
        # tRNA-Phe — it has to be refused by its position.
        off = GAP_C[0] - mitfi._GAP_FLANK_NT
        return [hit(TRN_PHE[0] + 1 - off, TRN_PHE[1] - off, "Y", "gta")]

    real_run = mitfi._run_mitfi
    mitfi._run_mitfi = fake_run
    try:
        audit = mitfi.apply_mitfi_fallback(
            rec, Path("/nonexistent/mitfi.jar"), CODE, tmp,
            expected_trna_count=6, source_gb=None,
        )
    finally:
        mitfi._run_mitfi = real_run

    trnas = [f for f in rec.features if f.type == "tRNA"]
    by_name = {}
    for f in trnas:
        by_name.setdefault(f.qualifiers["product"][0], []).append(
            (int(f.location.start) + 1, int(f.location.end)))

    check("the scan ran only on the two qualifying gaps",
          audit["gap_rescan"]["n_gaps"] == 2
          and sum(1 for a in asked if a.startswith("gap_")) == 2,
          f"n_gaps={audit['gap_rescan']['n_gaps']} fastas={asked}")

    # What the rule exists to find: the tRNA the whole-molecule pass does not
    # report, in molecule coordinates and not window ones.
    check("the gap tRNA-Leu goes in at molecule coordinates",
          by_name.get("tRNA-Leu") == [(LEU1[0] + 1, LEU1[1])],
          by_name.get("tRNA-Leu"))

    # Without the isoacceptor key, the already annotated Leu2 would block this one
    # forever — the case of the stingless bee trnL1, where 21 tRNAs already
    # included one Leu.
    leus = sorted(by_name.get("tRNA-Leu2", []) + by_name.get("tRNA-Leu", []))
    check("the two Leu isoacceptors coexist",
          leus == [(TRN_LEU2[0] + 1, TRN_LEU2[1]), (LEU1[0] + 1, LEU1[1])], leus)

    check("a gap hit whose midpoint lands on the flank is refused",
          "tRNA-Tyr" not in by_name, sorted(by_name))

    check("Leu/taa and Phe/gaa repeated in the whole-molecule pass stay out",
          len(by_name.get("tRNA-Leu2", [])) == 1
          and len(by_name.get("tRNA-Phe", [])) == 1,
          f"Leu2={by_name.get('tRNA-Leu2')} Phe={by_name.get('tRNA-Phe')}")

    check("the new Ile from the whole-molecule pass goes in",
          by_name.get("tRNA-Ile") == [(1100, 1160)], by_name.get("tRNA-Ile"))

    sources = {d["product"]: d.get("source") for d in audit["mitfi_added"]}
    check("the audit records where each tRNA came from",
          sources.get("tRNA-Ile") == "whole_molecule"
          and sources.get("tRNA-Leu") == f"gap_{GAP_A[0] + 1}_{GAP_A[1]}",
          sources)

    check("final count", audit["trnas_after"] == 5, audit["trnas_after"])

    # ── tRNA annotated without /anticodon, as MitoFinder writes it ───────────
    # The Leu2 annotated without an anticodon blocked every Leu by amino acid. The
    # anticodon comes from the whole-molecule hit on the same span and strand, and
    # the gap Leu1 goes in.
    rec2 = build_record()
    for f in rec2.features:
        f.qualifiers.pop("anticodon", None)
    off = GAP_A[0] - mitfi._GAP_FLANK_NT

    def fake_run2(fasta_path, mitfi_jar, genetic_code, raw_out):
        raw_out.write_text("stub\n", encoding="utf-8")
        text = Path(fasta_path).read_text()
        window = len(text.split("\n", 1)[1].replace("\n", ""))
        if window == L:
            return [hit(TRN_LEU2[0] + 1, TRN_LEU2[1], "L2", "UAA")]
        if Path(fasta_path).name == f"gap_{GAP_A[0] + 1}_{GAP_A[1]}.fa":
            return [hit(LEU1[0] + 1 - off, LEU1[1] - off, "L1", "UAG")]
        return []

    mitfi._run_mitfi = fake_run2
    try:
        audit2 = mitfi.apply_mitfi_fallback(
            rec2, Path("/nonexistent/mitfi.jar"), CODE, Path(tempfile.mkdtemp()),
            expected_trna_count=6, source_gb=None,
        )
    finally:
        mitfi._run_mitfi = real_run
    leu1 = [(int(f.location.start) + 1, int(f.location.end)) for f in rec2.features
            if f.type == "tRNA" and f.qualifiers["product"][0] == "tRNA-Leu"]
    check("no /anticodon: the anticodon comes from MiTFi and Leu1 goes in",
          leu1 == [(LEU1[0] + 1, LEU1[1])]
          and [d["anticodon"] for d in audit2["anticodon_from_mitfi"]] == ["UAA"],
          f"Leu1={leu1} anticodon_from_mitfi={audit2['anticodon_from_mitfi']}")

    print()
    if fails:
        print("TEST FAILED:", ", ".join(fails))
        return 1
    print("TEST OK")
    return 0


if __name__ == "__main__":
    sys.exit(main())
