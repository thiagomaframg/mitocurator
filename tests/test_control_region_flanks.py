#!/usr/bin/env python3
"""Standalone test: control-region flanks taken from the reference annotation.

- flanks_from_reference: the tRNAs next to the annotated control region; a side
  that is not a unique tRNA stays None; no annotation gives [].
- the flank search takes the largest gap between the two tRNAs, even with another
  tRNA on the way (a duplicated or spurious prediction inside the region).

    python tests/test_control_region_flanks.py
"""
import sys
from pathlib import Path

from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

sys.path.insert(0, str(Path(__file__).parent.parent))
from mitocurator.refinement import add_at_rich_region, flanks_from_reference

N = 5000
failures = []


def check(label, condition, got):
    print(f"{'OK  ' if condition else 'FAIL'} {label}: {got}")
    if not condition:
        failures.append(label)


def feature(kind, start, end, **qualifiers):
    return SeqFeature(FeatureLocation(start, end, strand=1), type=kind,
                      qualifiers={k: [v] for k, v in qualifiers.items()})


def record(*features):
    return SeqRecord(Seq("ACGT" * (N // 4)), id="REF.1", features=list(features))


def trna(start, name):
    return feature("tRNA", start, start + 70, product=name)


cds = feature("CDS", 100, 1500, gene="CYTB")
pro, phe = trna(1500, "tRNA-Pro"), trna(2800, "tRNA-Phe")

got = flanks_from_reference(record(cds, pro, feature("D-loop", 1570, 2800), phe))
check("D-loop between two tRNAs", got == [["tRNA-Pro", "tRNA-Phe"]], got)

region = feature("misc_feature", 1570, 2800, note="A+T rich region")
got = flanks_from_reference(record(cds, pro, region, phe))
check("misc_feature named as A+T-rich region", got == [["tRNA-Pro", "tRNA-Phe"]], got)

across = SeqFeature(CompoundLocation([FeatureLocation(4070, N, strand=1), FeatureLocation(0, 90, strand=1)]),
                    type="D-loop")
got = flanks_from_reference(record(feature("tRNA", 90, 160, product="tRNA-Phe"), cds,
                                   trna(4000, "tRNA-Pro"), across))
check("control region across the origin", got == [["tRNA-Pro", "tRNA-Phe"]], got)

rrn = feature("rRNA", 800, 1570, product="12S ribosomal RNA")
got = flanks_from_reference(record(rrn, feature("D-loop", 1570, 2800), trna(2800, "tRNA-Ile")))
check("rRNA on one side leaves it open", got == [[None, "tRNA-Ile"]], got)

got = flanks_from_reference(record(trna(100, "tRNA-Leu"), pro, trna(1570, "tRNA-Leu"),
                                   feature("D-loop", 1640, 2800), phe))
check("a tRNA name that occurs twice is not used", got == [[None, "tRNA-Phe"]], got)

got = flanks_from_reference(record(cds, pro, phe))
check("no control region annotated", got == [], got)

# Sample: Pro, 200 bp, Met (inside the region), 900 bp, Phe.
sample = record(cds, pro, trna(1770, "tRNA-Met"), trna(2740, "tRNA-Phe"), feature("CDS", 2810, 4900, gene="ND1"))
added = add_at_rich_region(sample, control_region_flanks=[["tRNA-Pro", "tRNA-Phe"]])
check("largest gap between the flanks, past another tRNA",
      added and (added["start"], added["end"]) == (1841, 2740), added and (added["start"], added["end"]))

sample = record(cds, pro, trna(2740, "tRNA-Phe"), feature("CDS", 2810, 4900, gene="ND1"))
added = add_at_rich_region(sample, control_region_flanks=[[None, "tRNA-Phe"]])
check("one open side: largest gap next to the other",
      added and (added["start"], added["end"]) == (1571, 2740), added and (added["start"], added["end"]))

# Linear molecule: what lies past the last gene is not between two tRNAs.
sample = record(trna(600, "tRNA-Pro"), feature("CDS", 1000, 3000, gene="CYTB"),
                trna(3500, "tRNA-Phe"), trna(4000, "tRNA-Met"))
added = add_at_rich_region(sample, control_region_flanks=[["tRNA-Pro", "tRNA-Phe"]], circular=False)
check("linear: no search across the ends",
      added and (added["start"], added["end"]) == (3001, 3500), added and (added["start"], added["end"]))

print(f"\n{'TEST OK' if not failures else 'TEST FAILED'}")
sys.exit(len(failures) > 0)
