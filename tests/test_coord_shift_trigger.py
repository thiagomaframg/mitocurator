#!/usr/bin/env python3
"""Standalone test for the COORD_SHIFT trigger in refinement.

A CDS whose boundary disagrees with the tblastn hit of the reference protein must
reach the problems list even with 0 internal stops and enough length to pass the
completeness checks — the annotator's blind spot. Checked here: that it fires on
a shifted boundary, that it stays quiet on an exact annotation, that it does not
fire across loci (moving a gene is not a boundary repair), that a deviation below
coord_shift_min_delta_nt stays out, and that the config switch turns it off.

A CDS annotated without its terminal stop codon is not a deviation at all — that
is an annotation convention, and stop_adjusted_span handles it — so the
below-the-floor case is a shift at the 5' end.
"""

import random
import sys
import tempfile
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

sys.path.insert(0, str(Path(__file__).parent.parent))
from mitocurator.refinement import find_cds_refinement_candidates

CODE  = 5
rng   = random.Random(23)
STOPS = {"TAA", "TAG"}
SHIFT = 30          # nt missing at the 3' end of the shifted gene
SMALL = 3           # extra nt at the gene's 5' end, below the floor (default 9).
                    # At the 5' end, not the 3': an annotation 3 nt short at the
                    # 3' end merely leaves out the stop codon, which is convention,
                    # not a shift — stop_adjusted_span compares it protein to protein.


def orf(n_codons: int) -> str:
    codons = []
    while len(codons) < n_codons:
        c = "".join(rng.choices("ATGC", weights=[35, 35, 15, 15], k=3))
        if c not in STOPS:
            codons.append(c)
    return "".join(codons) + "TAA"


def spacer(n: int) -> str:
    return "".join(rng.choices("AT", k=n))


def degrade(seq: str, rate: float = 0.12) -> str:
    return "".join(rng.choice([x for x in "ACGT" if x != b]) if rng.random() < rate else b
                   for b in seq)


def genbank(path: Path, seq: str, feats) -> None:
    rec = SeqRecord(Seq(seq), id="synth", name="synth", description="synthetic")
    rec.annotations["molecule_type"] = "DNA"
    for gene, s0, e0, strand in feats:
        rec.features.append(SeqFeature(
            FeatureLocation(s0, e0, strand=strand), type="CDS",
            qualifiers={"gene": [gene], "transl_table": [str(CODE)]},
        ))
    SeqIO.write(rec, str(path), "genbank")


def main() -> int:
    tmp = Path(tempfile.mkdtemp(prefix="coord_shift_"))

    cox1 = orf(200)   # 603 nt — shifted
    cytb = orf(150)   # 453 nt — exato
    nd1  = orf(120)   # 363 nt — annotated at another locus
    nd2  = orf(180)   # 543 nt — shifted only SMALL nt, below the floor

    ref_seq, ref_feats = "", []
    for gene, g in (("COX1", cox1), ("CYTB", cytb), ("ND1", nd1), ("ND2", nd2)):
        ref_seq += spacer(100)
        pos = len(ref_seq)
        ref_seq += g
        ref_feats.append((gene, pos, pos + len(g), 1))
    ref_gb = tmp / "reference.gb"
    genbank(ref_gb, ref_seq, ref_feats)

    mol = spacer(200)
    p_cox1 = len(mol); mol += cox1
    mol += spacer(150)
    p_cytb = len(mol); mol += cytb
    mol += spacer(150)
    p_nd1a = len(mol); mol += nd1            # intact copy, not annotated
    mol += spacer(250)
    p_nd1b = len(mol); mol += degrade(nd1)   # diverged copy, annotated
    mol += spacer(150)
    p_nd2 = len(mol); mol += nd2
    mol += spacer(200)

    mol_gb = tmp / "molecule.gb"
    genbank(mol_gb, mol, [
        ("COX1", p_cox1, p_cox1 + len(cox1) - SHIFT, 1),   # 30 nt curto no 3'
        ("CYTB", p_cytb, p_cytb + len(cytb),         1),   # exato
        ("ND1",  p_nd1b, p_nd1b + len(nd1),          1),   # another locus
        ("ND2",  p_nd2 + SMALL, p_nd2 + len(nd2),    1),   # 3 nt late at the 5' end: under the floor
    ])
    rec = SeqIO.read(str(mol_gb), "genbank")

    def run(enabled: bool, min_delta: int | None = None) -> pd.DataFrame:
        out = tmp / f"cds_{enabled}_{min_delta}.tsv"
        refine = {"cds_refinement_window": 300,
                  "find_coord_shift_candidates": enabled}
        if min_delta is not None:
            refine["coord_shift_min_delta_nt"] = min_delta
        cfg = {
            "project": {"genetic_code": CODE},
            "input": {"reference_gb": str(ref_gb)},
            "refinement": refine,
        }
        find_cds_refinement_candidates(cfg, rec, tmp / "pf.tsv", out)
        return pd.read_csv(out, sep="\t")

    df = run(True)
    reasons = dict(zip(df["gene"], df["problem_reason"]))
    fails = []

    def check(label, cond, got):
        print(f"{'OK  ' if cond else 'FAIL'} {label}: {got}")
        if not cond:
            fails.append(label)

    r = df[(df["gene"] == "COX1") & (df["problem_reason"] == "COORD_SHIFT")]
    check("COX1 shifted 30 nt fires COORD_SHIFT",
          len(r) == 1 and r.iloc[0]["delta_end"] == SHIFT,
          reasons.get("COX1") if not len(r) else f"delta_end={r.iloc[0]['delta_end']}")

    check("exact CYTB stays off the list",
          "CYTB" not in reasons, reasons.get("CYTB", "absent (correct)"))

    check("ND1 at another locus does not fire COORD_SHIFT",
          reasons.get("ND1") != "COORD_SHIFT", reasons.get("ND1", "absent"))

    check(f"ND2 shifted {SMALL} nt at the 5' end does not fire (default floor)",
          reasons.get("ND2") != "COORD_SHIFT", reasons.get("ND2", "absent"))

    df_low = run(True, SMALL)
    low = df_low[(df_low["gene"] == "ND2") & (df_low["problem_reason"] == "COORD_SHIFT")]
    check(f"ND2 fires with coord_shift_min_delta_nt={SMALL}",
          len(low) == 1 and low.iloc[0]["delta_start"] == -SMALL,
          f"delta_start={low.iloc[0]['delta_start']}" if len(low) else "absent")

    df_off = run(False)
    check("switch off does not fire",
          "COORD_SHIFT" not in set(df_off["problem_reason"].astype(str)),
          sorted(set(df_off["problem_reason"].astype(str))))

    # CYTB, exact above, with 60 N inside: no stop, same length and coverage, but
    # an unresolved stretch of the assembly.
    n0 = p_cytb + 150
    rec = rec[:]
    rec.seq = Seq(mol[:n0] + "N" * 60 + mol[n0 + 60:])
    df_n = run(True)
    rn = dict(zip(df_n["gene"], df_n["problem_reason"]))
    check("CYTB with 60 N fires AMBIGUOUS_BASES",
          rn.get("CYTB") == "AMBIGUOUS_BASES", rn.get("CYTB", "absent"))

    print()
    if fails:
        print("TEST FAILED:", ", ".join(fails))
        return 1
    print("TEST OK")
    return 0


if __name__ == "__main__":
    sys.exit(main())
