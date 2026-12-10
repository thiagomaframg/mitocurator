#!/usr/bin/env python3
"""E2 — score assembled/polished/curated molecules against the truth V* (real errors).

No answer key: the defects are whatever differs between the raw assembly (arm A0) and V*.
A gene counts as restored when V*'s gene span reappears exactly in the molecule (circular,
either strand), the same sequence-level criterion as evaluate.py. Per CDS of V*, one
column per arm; the genome-level table has the length, the edit blocks against V* and how
many edited bases fall inside CDS spans. A molecule is a FASTA (A0, A1) or a GenBank
(final_molecule.gb of a MitoCurator run).

usage: evaluate_e2.py --truth-fasta V.fasta --truth-cds-gb V.gb --out genes.tsv \
           --out-genome genome.tsv  A0=asm.fasta A1=polished.fasta A2=final_molecule.gb ...
"""
from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd
from Bio import SeqIO

from evaluate import edits_outside, edits_vs_truth, in_circular
from inject_errors import load_annotation


def load_molecule(path: Path) -> str:
    fmt = "genbank" if path.suffix in {".gb", ".gbk"} else "fasta"
    return str(next(SeqIO.parse(str(path), fmt)).seq).upper()


def circular_span(pos: set[int], n: int) -> tuple[int, int]:
    """[start, end) of the shortest circular stretch holding pos; end > n if it crosses the origin."""
    p = sorted(pos)
    gaps = [(p[(i + 1) % len(p)] - x) % n for i, x in enumerate(p)]
    i = gaps.index(max(gaps))
    start, last = p[(i + 1) % len(p)], p[i]
    return start, last + 1 + (n if last < start else 0)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--truth-fasta", type=Path, required=True)
    ap.add_argument("--truth-cds-gb", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--out-genome", type=Path, required=True)
    ap.add_argument("arms", nargs="+", help="LABEL=path, first one is the baseline A0")
    a = ap.parse_args()

    v = str(next(SeqIO.parse(str(a.truth_fasta), "fasta")).seq).upper()
    genes = load_annotation(a.truth_cds_gb)[1]
    arms = [x.split("=", 1) for x in a.arms]
    mols = {lab: load_molecule(Path(p)) for lab, p in arms}
    base = arms[0][0]
    n = len(v)
    spans = {g: circular_span(x[0], n) for g, x in genes.items()}

    rows = []
    for g, (s0, e0) in sorted(spans.items()):
        span = (v + v)[s0:e0]
        row = {"gene": g, "len": e0 - s0}
        for lab, mol in mols.items():
            row[lab] = in_circular(span, mol)
        row["defect"] = not row[base]
        rows.append(row)
    pd.DataFrame(rows).to_csv(a.out, sep="\t", index=False)

    windows = [w for s0, e0 in spans.values()
               for w in ([(s0, e0)] if e0 <= n else [(s0, n), (0, e0 - n)])]
    grows = []
    for lab, mol in mols.items():
        # A molecule far from V*'s size (a doubled or fragmented assembly) is not
        # aligned: difflib is quadratic and the edit script would mean nothing.
        sane = 0.9 * len(v) <= len(mol) <= 1.1 * len(v)
        edits = edits_vs_truth(v, mol) if sane else None
        in_cds = sum(r[lab] is False for r in rows)
        grows.append({
            "arm": lab, "v_len": len(v), "mol_len": len(mol),
            "identical_to_V": len(mol) == len(v) and in_circular(v, mol),
            "edit_blocks": len(edits) if edits is not None else ("no_anchor" if sane else "size_mismatch"),
            "edited_bases_outside_cds": edits_outside(edits, windows) if edits is not None else "-",
            "cds_not_restored": in_cds, "cds_total": len(rows),
        })
    pd.DataFrame(grows).to_csv(a.out_genome, sep="\t", index=False)
    print(pd.DataFrame(rows).to_string(index=False))
    print(pd.DataFrame(grows).to_string(index=False))


if __name__ == "__main__":
    main()
