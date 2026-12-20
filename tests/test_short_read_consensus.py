#!/usr/bin/env python3
"""Standalone test for short-read support in local_consensus.

Covers the two defects that blocked technology: illumina:

  1. _mafft_consensus was reference-free. Column gap fraction was computed over
     all reads, so with a read shorter than the gene every column exceeded
     mafft_gap_col_threshold and the consensus came back empty. Criterion: a
     1143 nt gene with one base inserted in the assembly must be reconstructed
     exactly from 150 bp reads, with the inserted base removed.

  2. _extract_reads_from_bam deduplicated by QNAME, which paired-end mates share,
     discarding one mate of every pair. Criterion: both mates survive, under
     distinct ids.
"""
import random
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent))
from mitocurator.local_consensus import _extract_reads_from_bam, _mafft_consensus

GENE_NT   = 1143
FLANK     = 200
INSERT_AT = 600
MIN_DEPTH = 5
MAJ_FREQ  = 0.70
GAP_THR   = 0.50


def build_case(rng):
    gene  = "".join(rng.choice("ACGT") for _ in range(GENE_NT))
    f5    = "".join(rng.choice("AT") for _ in range(FLANK))
    f3    = "".join(rng.choice("AT") for _ in range(FLANK))
    truth = f5 + gene + f3
    # assembly carries one spurious base inside the gene (frameshift)
    assembly = f5 + gene[:INSERT_AT] + "T" + gene[INSERT_AT:] + f3
    return gene, truth, assembly


def simulate_reads(truth, read_len, coverage, rng, err_rate=0.002):
    n = int(coverage * len(truth) / read_len)
    reads = []
    for _ in range(n):
        start = rng.randint(-read_len + 20, len(truth) - 20)
        lo, hi = max(0, start), min(len(truth), start + read_len)
        bases = list(truth[lo:hi])
        for i in range(len(bases)):
            if rng.random() < err_rate:
                bases[i] = rng.choice("ACGT")
        if len(bases) >= 50:
            reads.append("".join(bases))
    return reads


def test_consensus(tmp: Path) -> list[str]:
    failures = []
    for read_len, coverage in [(150, 40), (150, 80), (1343, 40)]:
        rng = random.Random(7)
        gene, truth, assembly = build_case(rng)
        reads = simulate_reads(truth, read_len, coverage, rng)

        gene_dir = tmp / f"r{read_len}_c{coverage}"
        gene_dir.mkdir(parents=True, exist_ok=True)
        anchor = gene_dir / "region.fa"
        anchor.write_text(f">region_TEST\n{assembly}\n")

        cons, _cmd, n_used, _sites, _unsupported = _mafft_consensus(
            reads, anchor, gene_dir, 8, GAP_THR, MAJ_FREQ, MIN_DEPTH, 500
        )

        exact   = cons == truth
        no_ns   = cons.count("N") == 0
        has_gene = gene in cons
        label = f"{read_len} bp @ {coverage}x"
        if not (exact and no_ns and has_gene):
            failures.append(
                f"CONSENSUS {label}: {len(cons)} nt (expected {len(truth)}), "
                f"Ns={cons.count('N')}, gene recovered={has_gene}"
            )
        print(f"{'OK  ' if exact and no_ns else 'FAIL'} {label}: {len(cons)} nt, "
              f"{n_used} reads, Ns={cons.count('N')}, exact={exact}")
    return failures


def test_paired_mates(tmp: Path) -> list[str]:
    ref  = "ACGT" * 50
    sam  = tmp / "pair.sam"
    bam  = tmp / "pair.bam"
    out  = tmp / "pair_reads.fa"
    r1   = ref[0:60]
    r2   = ref[80:140]
    sam.write_text(
        "@HD\tVN:1.6\tSO:coordinate\n"
        f"@SQ\tSN:region_TEST\tLN:{len(ref)}\n"
        f"pairA\t99\tregion_TEST\t1\t60\t60M\t=\t81\t140\t{r1}\t{'I'*60}\n"
        f"pairA\t147\tregion_TEST\t81\t60\t60M\t=\t1\t-140\t{r2}\t{'I'*60}\n"
    )
    subprocess.run(f"samtools view -b -o {bam} {sam}", shell=True, check=True)
    subprocess.run(f"samtools index {bam}", shell=True, check=True)

    n = _extract_reads_from_bam(bam, "region_TEST", out)
    ids = [ln[1:].strip() for ln in out.read_text().splitlines() if ln.startswith(">")]
    ok = n == 2 and sorted(ids) == ["pairA/1", "pairA/2"]
    print(f"{'OK  ' if ok else 'FAIL'} paired mates: {n} reads, ids={ids}")
    return [] if ok else [f"PAIRED: {n} reads, ids={ids} (expected 2: pairA/1, pairA/2)"]


def main():
    tmp = Path(sys.argv[1] if len(sys.argv) > 1 else "output_test/short_read")
    tmp.mkdir(parents=True, exist_ok=True)
    failures = test_consensus(tmp) + test_paired_mates(tmp)
    print(f"\n{'TEST OK' if not failures else 'TEST FAILED'}")
    for f in failures:
        print(f"  - {f}")
    sys.exit(len(failures))


if __name__ == "__main__":
    main()
