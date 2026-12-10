#!/usr/bin/env python3
"""Standalone test for the coverage floor on the pident cutoff.

_find_pident_cutoff separates the mitochondrial read population from NUMT reads
by looking for a valley in the per-read identity distribution, scanning from the
top down. That was calibrated on HiFi, where a read's HSP covers the whole gene.
With 150 bp reads the HSP is ~45 aa, and a 45 aa stretch of a conserved protein
matches the reference at 100% by chance: the top of the distribution fills with
short perfect hits, the scan takes that spike for the mitochondrial population,
and nearly every real read is discarded as NUMT. In COX1 of an anuran sample
that threw away 1042 of 1079 reads and left 20.6% of the protein covered.

The floor is PIDENT_MIN_COVERAGE_FRAC, on the fraction of the *reachable*
coverage a cutoff leaves standing. The three cases here are what that has to get
right, and the third is the one that makes the ratio the right measure instead of
absolute coverage.
"""

import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent))
from mitocurator.local_consensus import (PIDENT_MIN_COVERAGE_FRAC,
                                         _find_pident_cutoff)

PROT_LEN = 500
FLOOR    = 75.0


def hits(path: Path, reads) -> Path:
    """Synthetic hits_vs_reads.tsv.

    Columns as _run_tblastn_vs_reads asks for them:
    qaccver saccver pident length qstart qend sstart send evalue bitscore
    """
    lines = []
    for i, (pident, qstart, qend) in enumerate(reads):
        ln = qend - qstart + 1
        lines.append(f"GENE\tread{i}\t{pident:.3f}\t{ln}\t{qstart}\t{qend}"
                     f"\t1\t{ln * 3}\t1e-20\t{ln * 2}")
    path.write_text("\n".join(lines) + "\n")
    return path


def main() -> int:
    tmp = Path(tempfile.mkdtemp(prefix="pident_cov_"))
    fails = []

    def check(label, cond, got):
        print(f"{'OK  ' if cond else 'FAIL'} {label}: {got}")
        if not cond:
            fails.append(label)

    # (a) HiFi: two populations, each read covering the whole gene. The valley is
    # real and the coverage ratio is 1.0 because both populations cover everything
    # — the floor must not interfere. It is the stingless bee ND4 case.
    reads = ([(88.0, 1, PROT_LEN)] * 200) + ([(98.0, 1, PROT_LEN)] * 60)
    cutoff, min_hsp, info = _find_pident_cutoff(
        hits(tmp / "a.tsv", reads), FLOOR)
    check("HiFi bimodal: valley accepted, cutoff above the config floor",
          info.get("pident_cutoff_method") == "density_valley" and cutoff > FLOOR
          and info.get("pident_coverage_frac") == 1.0,
          f"{info.get('pident_cutoff_method')} cutoff={cutoff} "
          f"cov={info.get('pident_coverage_frac')}")

    # (b) PE150: a broad real mode at 90-96 with 45 aa HSPs covering the whole gene,
    # plus a short-match peak at 100% concentrated on a conserved block. The top
    # valley has to be refused by the coverage floor.
    real = [(90.0 + (i % 7), 1 + (i * 7) % (PROT_LEN - 45), 0) for i in range(300)]
    real = [(p, s, s + 44) for p, s, _ in real]
    peak  = [(100.0, 200, 244)] * 40
    cutoff, min_hsp, info = _find_pident_cutoff(
        hits(tmp / "b.tsv", real + peak), FLOOR)
    rej = info.get("pident_valleys_rejected") or []
    check("PE150 with a peak at 100%: top valley refused, falls to the config floor",
          info.get("pident_cutoff_method") == "config_floor" and cutoff == FLOOR
          and any(r["cutoff"] == 100.0 for r in rej),
          f"{info.get('pident_cutoff_method')} cutoff={cutoff} "
          f"refused={[(r['cutoff'], r['coverage_frac']) for r in rej]}")

    # (c) The confounder that makes the ratio the right measure, and not absolute
    # coverage: the reference has 100 more aa at the 5' end that this species
    # lacks, and no read covers that part. Absolute coverage is 80%, but the cutoff
    # discarded nothing — ratio 1.0, and the valley has to be accepted. It is the
    # stingless bee ND4L, which covers 78.9% of the reference and gives a ratio of 1.000.
    reads = ([(88.0, 101, PROT_LEN)] * 200) + ([(98.0, 101, PROT_LEN)] * 60)
    cutoff, min_hsp, info = _find_pident_cutoff(
        hits(tmp / "c.tsv", reads), FLOOR)
    check("divergence from the reference at the 5' end does not refuse the valley (the ratio is blind to it)",
          info.get("pident_cutoff_method") == "density_valley"
          and info.get("pident_coverage_frac") == 1.0,
          f"{info.get('pident_cutoff_method')} cutoff={cutoff} "
          f"cov={info.get('pident_coverage_frac')}")

    print(f"\nfloor in use: PIDENT_MIN_COVERAGE_FRAC = {PIDENT_MIN_COVERAGE_FRAC}")
    if fails:
        print("TEST FAILED:", ", ".join(fails))
        return 1
    print("TEST OK")
    return 0


if __name__ == "__main__":
    sys.exit(main())
