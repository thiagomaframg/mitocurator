#!/usr/bin/env python3
"""Standalone test: control-region flanks taken from the reference annotation.

- flanks_from_reference: the tRNAs next to the annotated control region; a side
  that is not a unique tRNA stays None; no annotation gives [].
- the flank search takes the largest gap between the two tRNAs, even with another
  tRNA on the way (a duplicated or spurious prediction inside the region).
- refine_annotation: input.reference_gb may hold several records, and the pair comes
  from the last one that gives a pair; the curated molecule is still a single record.

    python tests/test_control_region_flanks.py
"""
import contextlib
import io
import sys
import tempfile
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

sys.path.insert(0, str(Path(__file__).parent.parent))
from mitocurator.refinement import (add_at_rich_region, flanks_from_reference,
                                    refine_annotation)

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

# refine_annotation, the way the run gets there. The molecule has two gaps of 500 bp or
# more: Pro-Phe (1571..2740) and Met-Trp (3001..4200).
tmp = Path(tempfile.mkdtemp(prefix="flanks_"))


def named(rec, name):
    rec.id = rec.name = name
    rec.annotations["molecule_type"] = "DNA"
    return rec


def region_between(five, three):
    return record(cds, trna(1500, five), feature("D-loop", 1570, 2800), trna(2800, three))


def refine(label, *reference, molecules=1):
    """(annotated region or None, its inference, what the step printed)"""
    mol = named(record(cds, pro, trna(2740, "tRNA-Phe"), feature("CDS", 2810, 2930, gene="ND1"),
                       trna(2930, "tRNA-Met"), trna(4200, "tRNA-Trp"),
                       feature("CDS", 4270, 4990, gene="ND4")), "MOL.1")
    work = tmp / label
    work.mkdir()
    SeqIO.write([mol] * molecules, work / "mol.gb", "genbank")
    SeqIO.write(reference, work / "ref.gb", "genbank")
    config = {"project": {"genetic_code": 2, "topology": "circular"},
              "input": {"reference_gb": str(work / "ref.gb")},
              "refinement": {"find_missing_cds_candidates": False,
                             "find_cds_refinement_candidates": False}}
    printed = io.StringIO()
    with contextlib.redirect_stdout(printed):
        out = refine_annotation(config, work / "mol.gb", work / "out")
    added = [f for f in SeqIO.read(out, "genbank").features if "inference" in f.qualifiers]
    if not added:
        return None, "", printed.getvalue()
    f = added[0]
    return ((int(f.location.start) + 1, int(f.location.end)),
            " ".join(f.qualifiers["inference"]), printed.getvalue())


def ref_with(five, three, name):
    return named(region_between(five, three), name)


none_a, none_b = (named(record(cds, pro, phe), n) for n in ("NONE.1", "NONE.2"))
PRO_PHE, MET_TRP = (1571, 2740), (3001, 4200)

for label, reference, region, source in (
        ("one record", [ref_with("tRNA-Pro", "tRNA-Phe", "A.1")], PRO_PHE, "A.1"),
        ("pair in the first of two", [ref_with("tRNA-Pro", "tRNA-Phe", "A.1"), none_a], PRO_PHE, "A.1"),
        ("pair in the second of two", [none_a, ref_with("tRNA-Pro", "tRNA-Phe", "A.1")], PRO_PHE, "A.1"),
        ("two pairs, last wins", [ref_with("tRNA-Pro", "tRNA-Phe", "A.1"),
                                  ref_with("tRNA-Met", "tRNA-Trp", "B.1")], MET_TRP, "B.1"),
        ("two pairs, the other order", [ref_with("tRNA-Met", "tRNA-Trp", "B.1"),
                                        ref_with("tRNA-Pro", "tRNA-Phe", "A.1")], PRO_PHE, "A.1")):
    try:
        got, inference, printed = refine(label.replace(" ", "_"), *reference)
    except ValueError as e:
        check(label, False, e)
        continue
    check(f"{label}: region", got == region, got)
    check(f"{label}: record named in the inference and in the message",
          f"reference {source})" in inference and f"from reference {source}:" in printed,
          (inference, printed.strip()))

for label, reference in (("one record without a pair", [none_a]),
                         ("two records without a pair", [none_a, none_b])):
    try:
        got, _, printed = refine(label.replace(" ", "_"), *reference)
        check(f"{label}: A+T scan only", got is None and "A+T scan only" in printed, (got, printed.strip()))
    except ValueError as e:
        check(label, False, e)

try:
    refine("two_molecules", none_a, molecules=2)
    check("two curated molecules are refused", False, "accepted")
except ValueError as e:
    check("two curated molecules are refused", "mol.gb holds 2 records" in str(e), e)

print(f"\n{'TEST OK' if not failures else 'TEST FAILED'}")
sys.exit(len(failures) > 0)
