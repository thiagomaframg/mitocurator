#!/usr/bin/env python3
"""Standalone test: _apply_to_record keeps the start of a feature that begins where the splice does.

Such a feature (the "gene" of the repaired CDS, 1..1560, spliced as 0-1558) was
treated as one that begins INSIDE the edited stretch and had both ends shifted.
With a candidate shorter than the stretch it replaces, COX1 at the start of the
molecule got location 0..1559, which Biopython reads back as None, and step 7
crashed (Raja brachyura g_e10_s3, racon grid, 2026-12-03). In the middle of a
molecule the same rule moved the start silently. A feature that begins strictly
inside the stretch and leaves it is still shifted whole.
"""
import io
import sys
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

sys.path.insert(0, str(Path(__file__).parent.parent))
from mitocurator.local_consensus import _apply_to_record

fails = []


def check(label, got, want):
    ok = got == want
    print(f"{'OK  ' if ok else 'FAIL'} {label}: {got} (want {want})")
    if not ok:
        fails.append(label)


def parts(feat):
    return [(int(p.start), int(p.end)) for p in feat.location.parts]


for start0 in (0, 100):
    for delta in (-1, 3):
        end0 = start0 + 60
        rec = SeqRecord(Seq("A" * 300), id="m", name="m",
                        annotations={"molecule_type": "DNA", "topology": "circular"})
        two = (FeatureLocation(start0, start0 + 70, strand=1)
               + FeatureLocation(200, 220, strand=1))
        rec.features = [
            SeqFeature(FeatureLocation(start0, start0 + 63, strand=1), type="gene",
                       qualifiers={"gene": ["COX1"]}),
            SeqFeature(FeatureLocation(start0, end0, strand=1), type="CDS",
                       qualifiers={"gene": ["COX1"]}),
            SeqFeature(FeatureLocation(start0, start0 + 65, strand=1), type="misc_feature"),
            SeqFeature(FeatureLocation(start0 + 50, start0 + 80, strand=1), type="tRNA"),
            SeqFeature(two, type="misc_RNA"),
        ]
        _apply_to_record(rec, "COX1", start0, end0, 1, "C" * (60 + delta), True, 5)
        by = {f.type: f for f in rec.features}
        tag = f"start0={start0} delta={delta:+d}"
        check(f"gene of the repaired CDS keeps its start, {tag}",
              parts(by["gene"]), [(start0, start0 + 63 + delta)])
        check(f"repaired CDS span, {tag}", parts(by["CDS"]), [(start0, end0 + delta)])
        check(f"other feature at the splice start keeps its start, {tag}",
              parts(by["misc_feature"]), [(start0, start0 + 65 + delta)])
        check(f"feature starting inside the stretch is shifted whole, {tag}",
              parts(by["tRNA"]), [(start0 + 50 + delta, start0 + 80 + delta)])
        check(f"first part of a two-part feature keeps its start, {tag}",
              parts(by["misc_RNA"]), [(start0, start0 + 70 + delta), (200 + delta, 220 + delta)])

        buf = io.StringIO()
        SeqIO.write(rec, buf, "genbank")
        back = SeqIO.read(io.StringIO(buf.getvalue()), "genbank")
        check(f"every location survives GenBank, {tag}",
              sum(f.location is None for f in back.features), 0)

print(f"\n{'ALL OK' if not fails else f'{len(fails)} FAIL'}")
sys.exit(1 if fails else 0)
