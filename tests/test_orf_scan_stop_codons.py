#!/usr/bin/env python3
"""Standalone test for the ORF scan of refinement.find_missing_cds_candidates.

The stop codons that end an ORF come from project.genetic_code: AGA and AGG are
stops under code 2 and sense codons under code 5.
"""

import sys
import tempfile
from pathlib import Path

import pandas as pd
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

sys.path.insert(0, str(Path(__file__).parent.parent))
from mitocurator.refinement import find_missing_cds_candidates

failures = []


def check(label, cond, got):
    print(f"{'OK  ' if cond else 'FAIL'} {label}: {got}")
    if not cond:
        failures.append(label)


# Frame 0 of the plus strand is open under both codes; every other frame, on both
# strands, meets a TAA or TAG at least every 36 nt, below orf_min_nt.
UNIT = "CTAACCCCTAACGCCTAC" + "GCC" * 6
HALF = UNIT * 3                      # 108 nt
FLANK = "GCC" * 10                   # carries the one annotated feature


def scan(code, middle, tmp):
    record = SeqRecord(Seq(FLANK + HALF + middle + HALF + "TAA"), id="mito")
    record.features = [SeqFeature(FeatureLocation(0, len(FLANK), strand=1), type="tRNA")]
    expected = tmp / "expected.tsv"
    expected.write_text("gene\ttype\tstatus\nND1\tCDS\tMISSING\n")
    out = tmp / "candidates.tsv"
    config = {"project": {"genetic_code": code, "topology": "linear"},
              "refinement": {"orf_min_nt": 60}}
    find_missing_cds_candidates(config, record, expected, out)
    df = pd.read_csv(out, sep="\t")
    return sorted((r.strand, int(r.start), int(r.end), int(r.internal_stop_count))
                  for r in df.itertuples())


with tempfile.TemporaryDirectory() as d:
    tmp = Path(d)
    for codon in ("AGA", "AGG"):
        got = scan(2, codon, tmp)
        check(f"code 2: {codon} ends the ORF",
              got == [("+", 31, 138, 0), ("+", 142, 249, 0)], got)
        got = scan(5, codon, tmp)
        check(f"code 5: {codon} is read through", got == [("+", 31, 249, 0)], got)

print(f"\n{'TEST OK' if not failures else 'TEST FAILED'}")
sys.exit(len(failures) > 0)
