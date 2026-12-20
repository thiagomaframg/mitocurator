#!/usr/bin/env python3
"""Standalone test: tRNA fallback, rRNA ends, rotation, ORFs, QC, reference and
A+T region on the cases that went wrong.

Needs no external tool: MiTFi is replaced by a stub.
"""
import random
import sys
import tempfile
from pathlib import Path

import pandas as pd
import pysam
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import (BeforePosition, CompoundLocation, FeatureLocation,
                            SeqFeature)
from Bio.SeqRecord import SeqRecord

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from mitocurator import mitfi
from mitocurator.fetch_reference import cds_check
from mitocurator.final_molecule_preparation import detect_at_rich_region
from mitocurator.gene_qc import intergenic_regions
from mitocurator.io import read_record
from mitocurator.local_consensus import _read_stretches
from mitocurator.refinement import find_missing_cds_candidates, trim_rrna_ends_to_trnas
from mitocurator.rotate import remap_feature_simple, rotate_to_gene

rng = random.Random(16)
fails = []


def check(name, ok, detail=""):
    print(f"{'OK  ' if ok else 'FAIL'} {name}" + ("" if ok else f"  {detail}"))
    if not ok:
        fails.append(name)


def dna(n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def feat(a, b, ftype, name, strand=1):
    return SeqFeature(FeatureLocation(a, b, strand=strand), type=ftype,
                      qualifiers={"gene": [name], "product": [name]})


def record(seq, *features):
    rec = SeqRecord(Seq(seq), id="m", name="m", annotations={"molecule_type": "DNA"})
    rec.features = list(features)
    return rec


tmp = Path(tempfile.mkdtemp())

# tRNA fallback: the flagged feature goes, the other one of the same product stays
rec = record(dna(2000), feat(100, 165, "tRNA", "tRNA-Leu"), feat(300, 330, "tRNA", "tRNA-Leu"))
real = mitfi._run_mitfi
mitfi._run_mitfi = lambda *a: []
try:
    audit = mitfi.apply_mitfi_fallback(rec, Path("/none.jar"), 5, tmp,
                                       expected_trna_count=1, source_gb=None)
finally:
    mitfi._run_mitfi = real
left = [(int(f.location.start), int(f.location.end)) for f in rec.features]
check("a short tRNA triggers the fallback at the expected count", audit["mitfi_triggered"])
check("and only it is removed", left == [(100, 165)], left)
across = SeqFeature(CompoundLocation([FeatureLocation(1970, 2000, 1),
                                      FeatureLocation(0, 35, 1)]), type="tRNA")
check("a tRNA across the origin is not an artifact", not mitfi._trna_is_artifact(across))

# ARWEN anticodons reach a record rotated since the annotation
src = dna(1000)
run = tmp / "run1"
(run / "run1_MitoFinder_arwen_Final_Results").mkdir(parents=True)
(run / "run1_arwen").mkdir()
gb = run / "run1_MitoFinder_arwen_Final_Results" / "c1.gb"
SeqIO.write(record(src, feat(100, 165, "tRNA", "tRNA-Leu")), gb, "genbank")
(run / "run1_arwen" / "c1.arwen").write_text("1   mtRNA-Leu  [101,165]  35  (taa)\n")
rotated = record(src[500:] + src[:500], feat(600, 665, "tRNA", "tRNA-Leu"))
mitfi._attach_arwen_anticodons(rotated, gb)
check("anticodon recovered after rotation",
      rotated.features[0].qualifiers.get("anticodon") == ["taa"], rotated.features[0].qualifiers)

# rRNA ends and strand
rec = record(dna(3000), feat(100, 1000, "rRNA", "rrnL"), feat(970, 1040, "tRNA", "trnL", -1))
rows = trim_rrna_ends_to_trnas(rec, tmp / "r.tsv")
check("a tRNA of the other strand moves no rRNA end",
      int(rec.features[0].location.end) == 1000 and rows[0][-1] == "REVIEW_OPPOSITE_STRAND",
      rows)

# rotation
f = SeqFeature(FeatureLocation(BeforePosition(600), 700, strand=1), type="CDS")
moved = remap_feature_simple(f, 500, 1000).location
check("a partial end stays partial", str(moved) == "[<100:200](+)", moved)
o = SeqFeature(CompoundLocation([FeatureLocation(600, 650, 1), FeatureLocation(700, 750, 1)],
                                operator="order"), type="misc_feature")
check("order() stays order()", remap_feature_simple(o, 500, 1000).location.operator == "order")
try:
    rotate_to_gene({"project": {"topology": "linear"}}, tmp / "rot")
    refused = False
except RuntimeError:
    refused = True
check("a linear molecule is not rotated", refused)

# ORF coordinates on the minus strand
orf = "ATG" + "GCT" * 60 + "TAA"
spacer = "TAACTAA" * 20
seq = spacer + str(Seq(orf).reverse_complement()) + spacer[:77]
exp = tmp / "exp.tsv"
exp.write_text("gene\ttype\tstatus\nND3\tCDS\tMISSING\n")
out = tmp / "cand.tsv"
find_missing_cds_candidates(
    {"project": {"genetic_code": 5, "topology": "linear"}, "input": {}},
    record(seq, feat(0, 10, "tRNA", "trnA")), exp, out)
best = pd.read_csv(out, sep="\t")
best = best[best["strand"] == "-"].iloc[0]
s0, e0 = int(best["start"]) - 1, int(best["end"])
nt = str(Seq(seq[s0:e0]).reverse_complement())
check("the coordinates of a minus-strand ORF hold that ORF",
      "ATG" + "GCT" * 60 in nt and e0 - s0 == best["length_nt"]
      and "*" not in str(Seq(nt).translate(table=5)), (s0, e0, nt))

# intergenic regions
rec = record(dna(1000), feat(10, 500, "CDS", "A"), feat(100, 200, "tRNA", "B"),
             feat(600, 900, "CDS", "C"))
circ = intergenic_regions(rec, True)[["start", "end", "length"]].values.tolist()
lin = intergenic_regions(rec, False)[["start", "end", "length"]].values.tolist()
check("a nested feature makes no false gap, and the gap across the origin is listed",
      circ == [[501, 600, 100], [901, 10, 110]], circ)
check("a linear molecule keeps its two ends apart",
      lin == [[1, 10, 10], [501, 600, 100], [901, 1000, 100]], lin)

# one record per input
two = tmp / "two.fa"
two.write_text(">a\nACGT\n>b\nACGT\n")
try:
    read_record(two)
    refused = False
except ValueError:
    refused = True
check("a file with two records is refused", refused)

# reference proteins
def ref(nt):
    return record(nt, SeqFeature(FeatureLocation(0, len(nt), 1), type="CDS",
                                 qualifiers={"gene": ["ND3"], "transl_table": [5]}))
good = "ATG" + "GCT" * 20
for label, nt, bad in (("one stop", good + "TAA", False), ("truncated stop", good + "TA", False),
                       ("two stops", good + "TAATAA", True),
                       ("a length that is no stop", good + "GG", True)):
    got = [p for p in cds_check(ref(nt), None) if p.startswith("ND3") and "absent" not in p]
    check(f"reference CDS with {label}", bool(got) == bad, got)

# reads that back a base
bam = tmp / "r.bam"
header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "molecule", "LN": 1000}]}
with pysam.AlignmentFile(str(bam), "wb", header=header) as fh:
    for name, mapq in (("a", 60), ("a", 60), ("b", 0), ("c", 60)):
        r = pysam.AlignedSegment()
        r.query_name, r.reference_id, r.reference_start = name, 0, 0
        r.query_sequence, r.cigartuples, r.mapping_quality = "A" * 400, [(0, 400)], mapq
        fh.write(r)
pysam.index(str(bam))
check("one vote per read", len(_read_stretches(bam, 100, 200, 1000)) == 3)
check("and none below min_mapping_quality", len(_read_stretches(bam, 100, 200, 1000, 20)) == 2)

# A+T-rich region: bases, not window starts
gc = lambda n: "".join(rng.choice("GC") for _ in range(n))
seq = gc(2000) + "AT" * 400 + gc(2000)
got = detect_at_rich_region(seq, 500, 85.0, 500)
check("the region is the A+T stretch", (got["start"], got["end"]) == (2001, 2800), got)
seq = "AT" * 200 + gc(3000) + "AT" * 200
got = detect_at_rich_region(seq, 500, 85.0, 500)
check("also across the origin",
      (got["start"], got["end"], got["wraps_around_origin"]) == (3401, 400, "yes"), got)
check("and not across the ends of a linear molecule",
      detect_at_rich_region(seq, 500, 85.0, 500, circular=False) is None)

print(f"\n{len(fails)} failure(s)")
sys.exit(1 if fails else 0)
