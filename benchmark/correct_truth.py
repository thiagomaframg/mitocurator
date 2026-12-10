#!/usr/bin/env python3
"""Correct the truth V where the reads of the same run contradict it.

The "same individual" truth is an assembly, and it can be wrong: in the E1 controls
(no error injected) the pipeline changed OZ471064.1 (Apis) and OW052000.1
(Nematostella) at sites where ~200-1900 reads carry the pipeline's version and
0-47 carry V's. Left as they are, those sites count correct repairs as false ones.

The candidate sites are the edits of a control run's final molecule against V
(edits within 40 nt form one block). For each block, a k-mer with 12 nt of
untouched flank on each side is built in V's version and in the output's, and its
exact occurrences (both strands) are counted in the reads. A block is corrected
only when the output's version has at least --min-reads reads and at least
--min-frac of the reads that carry either version. Everything else stays as in V
and is listed with its counts. The reads here are only counted, never assembled:
the pipeline's consensus proposes the site, the raw reads decide.

usage: correct_truth.py <V.fasta> <control final_molecule.gb> <reads.fastq.gz>
                        <out V_corrected.fasta> <out corrections.tsv>
"""
from __future__ import annotations

import argparse
import gzip
from pathlib import Path

from Bio import SeqIO

from evaluate import edits_vs_truth, rc  # same directory

FLANK = 12
MERGE_NT = 40


def blocks_of(edits):
    blocks = []
    for e in edits:
        if blocks and e[1] - blocks[-1][-1][2] <= MERGE_NT:
            blocks[-1].append(e)
        else:
            blocks.append([e])
    return blocks


def versions(v: str, block):
    a, z = block[0][1], block[-1][2]
    out, pos = [], a
    for _, i1, i2, alt in block:
        out.append(v[pos:i1]); out.append(alt); pos = i2
    left, right = v[max(0, a - FLANK):a], v[z:z + FLANK]
    return a, z, "".join(out), left + v[a:z] + right, left + "".join(out) + right


def count_reads(reads: Path, kmers: dict[str, list]) -> None:
    """kmers: k-mer -> [count]; both strands are looked up."""
    both = {}
    for k, box in kmers.items():
        both.setdefault(k, []).append(box); both.setdefault(rc(k), []).append(box)
    with gzip.open(reads, "rt") as fh:
        for n, line in enumerate(fh):
            if n % 4 == 1:
                for k, boxes in both.items():
                    if k in line:
                        for box in boxes:
                            box[0] += 1


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("truth_fasta", type=Path)
    ap.add_argument("final_gb", type=Path)
    ap.add_argument("reads", type=Path)
    ap.add_argument("out_fasta", type=Path)
    ap.add_argument("out_tsv", type=Path)
    ap.add_argument("--min-reads", type=int, default=20)
    ap.add_argument("--min-frac", type=float, default=0.9)
    a = ap.parse_args()

    rec = next(SeqIO.parse(str(a.truth_fasta), "fasta"))
    v = str(rec.seq).upper()
    mol = str(SeqIO.read(str(a.final_gb), "genbank").seq).upper()
    edits = edits_vs_truth(v, mol)
    if edits is None:
        raise SystemExit("final molecule could not be put on V's origin")

    rows, kmers = [], {}
    for b in blocks_of(edits):
        s, z, alt, kv, ko = versions(v, b)
        rows.append({"v_start0": s, "v_end0": z, "n_edits": len(b), "v_version": v[s:z] or "-",
                     "out_version": alt or "-", "kmer_v": kv, "kmer_out": ko})
        kmers.setdefault(kv, [0])
        kmers.setdefault(ko, [0])
    count_reads(a.reads, kmers)

    new = v
    for r in sorted(rows, key=lambda r: r["v_start0"], reverse=True):
        nv, no = kmers[r["kmer_v"]][0], kmers[r["kmer_out"]][0]
        r["reads_v"], r["reads_out"] = nv, no
        frac = no / (nv + no) if nv + no else 0.0
        r["out_fraction"] = round(frac, 3)
        r["corrected"] = no >= a.min_reads and frac >= a.min_frac
        if r["corrected"]:
            alt = "" if r["out_version"] == "-" else r["out_version"]
            new = new[:r["v_start0"]] + alt + new[r["v_end0"]:]

    a.out_fasta.write_text(f">{rec.id}_read_corrected\n{new}\n")
    cols = ["v_start0", "v_end0", "n_edits", "v_version", "out_version", "reads_v",
            "reads_out", "out_fraction", "corrected"]
    with open(a.out_tsv, "w") as out:
        out.write("\t".join(cols) + "\n")
        for r in sorted(rows, key=lambda r: r["v_start0"]):
            out.write("\t".join(str(r[c]) for c in cols) + "\n")
    n = sum(r["corrected"] for r in rows)
    print(f"{n}/{len(rows)} blocks corrected: {len(v)} -> {len(new)} bp; {a.out_tsv}")


if __name__ == "__main__":
    main()
