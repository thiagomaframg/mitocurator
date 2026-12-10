#!/usr/bin/env python3
"""Standalone test: a linear molecule's two ends are never joined.

A circular molecule has one gap across the origin; a linear one has two loose
ends. Treating a linear contig as circular joined them into an A+T-rich region
that does not exist, annotated as a join of the contig's last and first bases.

- refinement._intergenic_gaps: wrap gap only when circular; when linear, each
  unannotated end is its own gap.
- add_at_rich_region: on a linear molecule the region never wraps.
- final_molecule_preparation.detect_at_rich_region: the sliding window does not
  cross the end of a linear molecule.
"""
import sys
from pathlib import Path

from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

sys.path.insert(0, str(Path(__file__).parent.parent))
from mitocurator.final_molecule_preparation import detect_at_rich_region
from mitocurator.refinement import _intergenic_gaps, add_at_rich_region

failures = []


def check(label, cond, got):
    print(f"{'OK  ' if cond else 'FAIL'} {label}: {got}")
    if not cond:
        failures.append(label)


# AT-rich at both ends (600 nt each), GC core with one CDS in the middle.
at_end = "AT" * 300
core = "GC" * 1500
seq = at_end + core + at_end
n = len(seq)
r = SeqRecord(Seq(seq), id="t", annotations={"molecule_type": "DNA"})
r.features.append(SeqFeature(FeatureLocation(600, n - 600, strand=1), type="CDS",
                             qualifiers={"gene": ["COX1"]}))

circ = _intergenic_gaps(r, circular=True)
check("circular: one gap, across the origin",
      [(g["start0"], g["end0"], g["wrap"]) for g in circ] == [(n - 600, 600, True)], circ)

lin = _intergenic_gaps(r, circular=False)
check("linear: two terminal gaps, none wraps",
      [(g["start0"], g["end0"], g["wrap"]) for g in lin] == [(0, 600, False), (n - 600, n, False)],
      lin)

r_lin = r[:]
added = add_at_rich_region(r_lin, min_len=500, min_at=75.0, control_region_flanks=[],
                           circular=False)
loc = r_lin.features[-1].location
check("linear: A+T region is a single span inside the molecule",
      added is not None and len(loc.parts) == 1, loc)

w = 500
det = detect_at_rich_region(seq, w, 85.0, 50, circular=False)
check("linear sliding window: does not wrap",
      det is not None and det["wraps_around_origin"] == "no", det)
det_c = detect_at_rich_region(seq, w, 85.0, 50, circular=True)
check("circular sliding window: still wraps",
      det_c is not None and det_c["wraps_around_origin"] == "yes", det_c)

print(f"\n{'TEST OK' if not failures else 'TEST FAILED'}")
sys.exit(len(failures) > 0)
