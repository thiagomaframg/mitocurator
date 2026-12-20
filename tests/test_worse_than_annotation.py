#!/usr/bin/env python3
"""Standalone test for the REJECTED_WORSE_THAN_ANNOTATION gate in local_consensus.

The other gates measure the candidate alone: internal stops, N fraction, identity
floor, anchor in the assembly. None compares the candidate with the annotation it
will replace, which is why the COX3 of a fish sample came out as SUGGEST cutting 29 codons
off a gene that tblastn of the reference already covered whole at 98.9% — the read
pool of that locus was NUMT.

The gate has two rulers, and each catches what the other cannot see:

  [a] against the reference — identity must not drop, and coverage must not move
      away from 100%. Coverage enters as **distance** from 100%, not raw,
      otherwise an annotation that runs past the end of the reference protein
      (102%) would look better than the candidate that fixes it (100%).
  [b] independent of the reference — a candidate that **shortens** the annotation
      must not drop the stop codon it had. It is the ruler [a] cannot be, because
      the reference itself may be truncated. A truncated T/TA stop right before
      the next RNA counts as a stop (see test_incomplete_stop.py).

Five genes, the five situations the gate has to tell apart. The assembly sequence
is the truth except in STOPSUB; what changes is the annotation, or the origin of
the reads:

  1. TRUNC   — annotation 90 nt short at the 5' end. Reads from the true molecule;
               the candidate recovers the whole gene, identity goes up.
               Expected: APPLIED. It is a fish ND4 (1182 → 1380 nt, 82.4 → 96.1%).
  2. NUMT    — exact annotation, but every read of the locus comes from a 6%
               divergent copy: the candidate is that copy and identity drops.
               Expected: REJECTED_WORSE_THAN_ANNOTATION by ruler [a]. It is the COX3.
  3. REFCUT  — the **reference** stops before the gene's real TAA, farther than a
               candidate may run past it; the assembly annotation runs to the TAA.
               The candidate, anchored on the reference, would shorten the gene and
               throw the TAA away.
               Expected: REJECTED_WORSE_THAN_ANNOTATION by ruler [b] — and note
               that [a] would approve, because by the truncated reference the
               candidate "fixes excess coverage".
  4. OVERRUN — a gene without a complete stop (it ends in a sense codon) and an
               annotation that runs 15 nt into the spacer. The candidate trims to
               the reference boundary; there is no stop to lose.
               Both rulers approve it, but the new CDS would have no stop codon
               and no T/TA before an RNA: COORD_SHIFT refuses such an end.
               Expected: REJECTED_INVALID_ENDS, annotation kept.
  5. STOPSUB — exact annotation ending in TAA, but the assembly carries one
               substitution that makes an internal stop. The candidate from the
               reads may end at the last sense codon, without the TAA: same sense
               codons as the annotation, so it does not shorten the gene.
               Expected: APPLIED, and the applied CDS equal to the truth with its
               TAA, taken back from the assembly. It is the B. terrestris COX3 and
               COX1 of the E1 benchmark, refused while [b] counted shortening with <=.
               A tRNA is also predicted running RNA_INTO nt into the gene's 5' end:
               the splice is on the candidate's own footprint, so the gene must not
               slide off its place to accommodate the prediction (A. mellifera COX2
               and N. vectensis ND4L of the E1 controls) — the overlap only goes to
               the audit as rna_boundary_conflict.

The divergence of case 2 is applied codon by codon and never creates a stop,
otherwise the candidate would die earlier in REJECTED_STOPS_REMAIN and the gate
would not be exercised.
"""
import random
import sys
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import FeatureLocation, SeqFeature

sys.path.insert(0, str(Path(__file__).parent.parent))
from mitocurator.local_consensus import repair_cds_local_consensus

CODE     = 5             # invertebrate: TAA and TAG are the stops
STOPS    = {"TAA", "TAG"}
GENES    = {"TRUNC": 900, "NUMT": 870, "REFCUT": 690, "OVERRUN": 750, "STOPSUB": 720}
TRUNC_NT = 90            # how much the TRUNC annotation loses at the 5' end
REFCUT_NT = 30           # how far before the gene's end the REFCUT reference stops,
                         # beyond the margin a candidate may run past it
OVER_NT  = 15            # how far the OVERRUN annotation runs into the spacer
RNA_INTO = 12            # how far the tRNA predicted before STOPSUB runs into it
TAIL     = "AAACCCAAACCCAAA"   # in-frame tail without a stop, right after OVERRUN
SPACER   = 400
READ_LEN = 1200
COVER    = 70
ERR_RATE = 0.001
DIVERGE  = 0.06          # divergence of the NUMT-like copy, per codon


def random_cds(n_nt: int, rng: random.Random, terminal_stop: bool = True) -> str:
    """In-frame CDS: ATG, codons without an internal stop, TAA at the end if asked."""
    codons = ["ATG"]
    target = n_nt // 3 - (1 if terminal_stop else 0)
    while len(codons) < target:
        c = "".join(rng.choice("ACGT") for _ in range(3))
        if c not in STOPS:
            codons.append(c)
    if terminal_stop:
        codons.append("TAA")
    return "".join(codons)


def diverge_cds(cds: str, rng: random.Random) -> str:
    """Substitute bases without ever producing an internal stop."""
    codons = [cds[i:i + 3] for i in range(0, len(cds), 3)]
    out = []
    for k, c in enumerate(codons):
        if k == 0 or k == len(codons) - 1:   # keep the initial ATG and the final TAA
            out.append(c)
            continue
        new = c
        for _ in range(8):
            cand = "".join(
                rng.choice([b for b in "ACGT" if b != x]) if rng.random() < DIVERGE else x
                for x in c
            )
            if cand not in STOPS:
                new = cand
                break
        out.append(new)
    return "".join(out)


def build(rng):
    """True molecule and 0-based coordinates of each gene."""
    parts, coords, pos = [], {}, 0
    parts.append("".join(rng.choice("AT") for _ in range(SPACER))); pos += SPACER
    for gene, n in GENES.items():
        # OVERRUN is the only one without a terminal stop: the gene whose annotation
        # can run into the spacer with no stop at stake.
        cds = random_cds(n, rng, terminal_stop=(gene != "OVERRUN"))
        coords[gene] = (pos, pos + len(cds))
        parts.append(cds); pos += len(cds)
        if gene == "OVERRUN":
            parts.append(TAIL); pos += len(TAIL)
        parts.append("".join(rng.choice("AT") for _ in range(SPACER))); pos += SPACER
    return "".join(parts), coords


def write_gb(path: Path, seq: str, coords: dict, name: str, trnas: dict = {}):
    rec = SeqRecord(Seq(seq), id=name, name=name, description=name,
                    annotations={"molecule_type": "DNA", "topology": "circular"})
    for gene, (a, b) in coords.items():
        rec.features.append(SeqFeature(FeatureLocation(a, b, strand=1), type="CDS",
                                       qualifiers={"gene": [gene]}))
    for gene, (a, b) in trnas.items():
        rec.features.append(SeqFeature(FeatureLocation(a, b, strand=1), type="tRNA",
                                       qualifiers={"gene": [gene]}))
    SeqIO.write(rec, str(path), "genbank")


def write_reads(source: str, path: Path, rng):
    n = int(COVER * len(source) / READ_LEN)
    with open(path, "w") as fh:
        for i in range(n):
            start = rng.randint(-READ_LEN + 300, len(source) - 300)
            lo, hi = max(0, start), min(len(source), start + READ_LEN)
            bases = list(source[lo:hi])
            for j in range(len(bases)):
                if rng.random() < ERR_RATE:
                    bases[j] = rng.choice("ACGT")
            s = "".join(bases)
            fh.write(f"@r{i}\n{s}\n+\n{'I' * len(s)}\n")


def main():
    tmp = Path(sys.argv[1] if len(sys.argv) > 1 else "output_test/worse_than_annotation")
    tmp.mkdir(parents=True, exist_ok=True)
    rng = random.Random(17)

    truth, coords = build(rng)

    # Reference: the truth, with REFCUT stopping REFCUT_NT before the gene's TAA.
    # That is what makes a candidate anchored on it want to shorten the assembly gene.
    ref_coords = dict(coords)
    a, b = coords["REFCUT"]
    ref_coords["REFCUT"] = (a, b - REFCUT_NT)
    ref_gb = tmp / "reference.gb"
    write_gb(ref_gb, truth, ref_coords, "ref")

    # Reads: the truth, with the NUMT locus swapped for the divergent copy. Every
    # read of that locus comes from the copy, so there is no mitochondrial
    # population for the pident filter to separate — the candidate is the copy,
    # and that is what the gate catches.
    na, nb = coords["NUMT"]
    reads_src = truth[:na] + diverge_cds(truth[na:nb], rng) + truth[nb:]
    reads_fq = tmp / "reads.fastq"
    write_reads(reads_src, reads_fq, rng)

    # Assembly: the truth, except one codon in the middle of STOPSUB turned into a
    # stop by a single substitution; elsewhere what changes is the annotation.
    sa, _ = coords["STOPSUB"]
    mid = sa + 3 * 120
    codon = truth[mid:mid + 3]
    new = next(codon[:i] + b + codon[i + 1:] for i in range(3) for b in "ACGT"
               if codon[:i] + b + codon[i + 1:] in STOPS)
    asm_seq = truth[:mid] + new + truth[mid + 3:]
    asm_coords = dict(coords)
    asm_coords["TRUNC"] = (coords["TRUNC"][0] + TRUNC_NT, coords["TRUNC"][1])
    asm_coords["OVERRUN"] = (coords["OVERRUN"][0], coords["OVERRUN"][1] + OVER_NT)
    asm_gb = tmp / "assembly.gb"
    write_gb(asm_gb, asm_seq, asm_coords, "synth",
             trnas={"tRNA-Gly": (sa - 60, sa + RNA_INTO)})
    record, = SeqIO.parse(str(asm_gb), "genbank")

    problems = []
    for gene, (s0, e0) in asm_coords.items():
        aa = str(Seq(asm_seq[s0:e0]).translate(table=CODE))
        problems.append({"gene": gene, "start": s0 + 1, "end": e0, "strand": "+",
                         "internal_stop_count": aa.rstrip("*").count("*"),
                         "problem_reason": "COORD_SHIFT"})

    config = {
        "project": {"name": "worse_than_annotation", "genetic_code": CODE},
        "input":   {"mitogenome": str(asm_gb), "reference_gb": str(ref_gb)},
        "output":  {"outdir": str(tmp)},
        "reads":   {"hifi": str(reads_fq), "technology": "hifi"},
        "local_consensus": {"apply_genes": "all", "apply_without_review": True,
                        "flank_bp": 200, "min_mq": 20, "min_depth": 5,
                            "maj_freq": 0.70, "threads": 8},
    }
    entries = repair_cds_local_consensus(config, record, problems, tmp, mode="apply")

    by_gene = {e["gene"]: e for e in entries if e["gene"] in GENES}
    # (expected action, which ruler has to be responsible)
    expected = {
        "TRUNC":   ("APPLIED",                        None),
        "NUMT":    ("REJECTED_WORSE_THAN_ANNOTATION", "worse_by_reference"),
        "REFCUT":  ("REJECTED_WORSE_THAN_ANNOTATION", "drops_terminal_stop"),
        "OVERRUN": ("REJECTED_INVALID_ENDS",          "invalid_ends"),
        "STOPSUB": ("APPLIED",                        None),
    }

    failures = []
    for gene, (want, ruler) in expected.items():
        e = by_gene.get(gene)
        if e is None:
            failures.append(f"{gene}: no entry in the audit log")
            continue
        ev = e["evidence"]
        ai, ac = ev.get("annotated_protein_identity_pct"), ev.get("annotated_protein_coverage_pct")
        ci, cc = ev.get("ref_protein_identity_pct"), ev.get("ref_protein_coverage_pct")
        ok_action = e["action"] == want
        ok_ruler = ruler is None or bool(ev.get(ruler))
        print(f"{'OK  ' if (ok_action and ok_ruler) else 'FAIL'} {gene:8s} {e['action']:31s} "
              f"annotation {ai}% / {ac}% (stop {ev.get('annotated_terminal_stop')})  →  "
              f"candidate {ci}% / {cc}%  "
              f"[worse_by_ref={ev.get('worse_by_reference')} drops_stop={ev.get('drops_terminal_stop')}]")
        if not ok_action:
            failures.append(f"{gene}: action {e['action']}, expected {want}")
        if not ok_ruler:
            failures.append(f"{gene}: refused, but not by {ruler} — the wrong ruler fired")

    # Refused genes have to stay intact in the molecule, not only in the audit log.
    written = {f.qualifiers["gene"][0]: len(f.extract(record.seq))
               for f in record.features if f.type == "CDS"}
    for gene in ("NUMT", "REFCUT", "OVERRUN"):
        expected_nt = asm_coords[gene][1] - asm_coords[gene][0]
        if written.get(gene) != expected_nt:
            failures.append(f"{gene}: the molecule ended with {written.get(gene)} nt, "
                          f"expected {expected_nt} — the gate did not stop the splice")
        else:
            print(f"OK   {gene:8s} molecule intact at the refused gene ({expected_nt} nt)")

    # STOPSUB: the repaired gene goes back with its stop, taken from the assembly
    # right after the candidate (_full_stop_after), not left out of the CDS.
    sa, sb = coords["STOPSUB"]
    feat = next(f for f in record.features if f.type == "CDS" and f.qualifiers["gene"][0] == "STOPSUB")
    got = str(feat.extract(record.seq))
    if got != truth[sa:sb]:
        failures.append(f"STOPSUB: the molecule ended with {len(got)} nt "
                        f"({got[-3:]}), expected the true {sb - sa} nt ending in TAA")
    else:
        print(f"OK   STOPSUB  applied CDS equals the truth ({sb - sa} nt, ends in {got[-3:]})")
    ev = by_gene["STOPSUB"]["evidence"]
    if ev.get("rna_boundary_snap_nt") != 0 or ev.get("rna_boundary_conflict") is not True:
        failures.append(f"STOPSUB: snap {ev.get('rna_boundary_snap_nt')}, conflict "
                        f"{ev.get('rna_boundary_conflict')} — expected no slide, conflict recorded")
    else:
        print("OK   STOPSUB  footprint kept against the overlapping tRNA; conflict in the audit")

    print(f"\n{'TEST OK' if not failures else 'TEST FAILED'}")
    for f in failures:
        print(f"  - {f}")
    sys.exit(len(failures))


if __name__ == "__main__":
    main()
