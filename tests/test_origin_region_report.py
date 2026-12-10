#!/usr/bin/env python3
"""Standalone test: a feature across the origin is reported with its own ends.

The tables and the report took the lowest and highest coordinate of the parts, so
a control region join(3801..4000,1..100) came out as 1..4000, the whole
molecule. The GenBank record was right.

- at_rich_region.tsv and the report: start > end, summed length, A+T content.
- final_molecule_feature_inventory.tsv: the same, on both strands; a join that
  does not cross the origin keeps its outer ends.
"""
import csv
import sys
import tempfile
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

sys.path.insert(0, str(Path(__file__).parent.parent))
from mitocurator.final_molecule_preparation import run_final_molecule_preparation

failures = []


def check(label, cond, got):
    print(f"{'OK  ' if cond else 'FAIL'} {label}: {got}")
    if not cond:
        failures.append(label)


def join(strand, *spans):
    parts = [FeatureLocation(a, b, strand=strand) for a, b in spans]
    return CompoundLocation(parts[::-1] if strand == -1 else parts)


n = 4000
record = SeqRecord(Seq("AT" * 50 + "GC" * 1850 + "AT" * 100), id="t", name="t",
                   annotations={"molecule_type": "DNA", "topology": "circular"})
record.features = [
    SeqFeature(join(1, (3800, n), (0, 100)), type="misc_feature",
               qualifiers={"note": ["putative mitochondrial control region"]}),
    SeqFeature(join(-1, (3900, n), (0, 50)), type="tRNA", qualifiers={"product": ["tRNA-Gln"]}),
    SeqFeature(join(1, (500, 800), (801, 1100)), type="rRNA", qualifiers={"product": ["rrnS"]}),
]

with tempfile.TemporaryDirectory() as tmp:
    gb = Path(tmp) / "in.gb"
    SeqIO.write(record, gb, "genbank")
    out = Path(tmp) / "out"
    run_final_molecule_preparation({"project": {"genetic_code": 5, "gb_division": "INV"}}, gb, out)

    at = next(csv.DictReader(open(out / "at_rich_region.tsv"), delimiter="\t"))
    check("control region: its own ends and length",
          (at["start"], at["end"], at["length"], at["wraps_around_origin"]) == ("3801", "100", "300", "yes"), at)
    check("control region: A+T content given", at["at_percent"] == "100.0", at["at_percent"])
    report = (out / "final_molecule_report.md").read_text()
    check("report line", "3801..100 (length=300 bp, AT=100.0%)" in report,
          [x for x in report.splitlines() if "control region" in x])

    inv = {r["feature_type"]: (r["start"], r["end"], r["length_nt"]) for r in
           csv.DictReader(open(out / "final_molecule_feature_inventory.tsv"), delimiter="\t")}
    check("inventory: control region", inv["misc_feature"] == ("3801", "100", "300"), inv["misc_feature"])
    check("inventory: minus strand across the origin", inv["tRNA"] == ("3901", "50", "150"), inv["tRNA"])
    check("inventory: a join inside the molecule is unchanged", inv["rRNA"] == ("501", "1100", "600"), inv["rRNA"])

print(f"\n{'TEST OK' if not failures else 'TEST FAILED'}")
sys.exit(len(failures) > 0)
