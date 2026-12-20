#!/usr/bin/env python3
"""Standalone test: _apply_to_record leaves the annotation consistent with the edit.

The candidate's strand is written on the CDS, a CDS with no gene name is not taken
for the gene under repair, a re-anchored gene never ends up without a CDS, and a
feature inside a deleted stretch moves with its bases. No external tool needed.
"""
import sys
from pathlib import Path

from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from mitocurator.local_consensus import _apply_to_record, _neighbour_regression

fails = []


def check(name, ok, detail=""):
    print(f"{'OK  ' if ok else 'FAIL'} {name}" + ("" if ok else f"  {detail}"))
    if not ok:
        fails.append(name)


def feat(kind, s, e, strand=1, **quals):
    return SeqFeature(FeatureLocation(s, e, strand=strand), type=kind,
                      qualifiers={k: [v] for k, v in quals.items()})


def record(*features, n=120):
    return SeqRecord(Seq("ACGT" * (n // 4)), id="m", features=list(features))


def cds_of(rec, gene):
    return [f for f in rec.features if f.type == "CDS" and f.qualifiers.get("gene") == [gene]]


# 1. minus-strand candidate over a CDS annotated on the plus strand
rec = record(feat("CDS", 30, 39, 1, gene="ND3", codon_start="2",
                  transl_except="(pos:39,aa:TERM)"))
_apply_to_record(rec, "ND3", 30, 39, -1, "ATGGCCTAA", 5)
c = cds_of(rec, "ND3")
check("the CDS takes the validated strand",
      len(c) == 1 and str(c[0].extract(rec.seq)) == "ATGGCCTAA", [str(f.location) for f in c])
check("codon_start reset and stale transl_except dropped",
      c[0].qualifiers["codon_start"] == [1] and "transl_except" not in c[0].qualifiers,
      c[0].qualifiers)

# 2. a CDS with only /locus_tag, away from the edit
rec = record(feat("CDS", 90, 99, locus_tag="x_1"), feat("CDS", 30, 39, gene="ND3"))
_apply_to_record(rec, "ND3", 30, 39, 1, "ATGGCCTAA", 5)
check("a CDS without a gene name stays", any(f.qualifiers.get("locus_tag") == ["x_1"]
                                             for f in rec.features))

# 3. gene re-anchored away from its annotation
rec = record(feat("CDS", 90, 99, gene="ND3"))
_apply_to_record(rec, "ND3", 30, 39, 1, "ATGGCCTAA", 5)
check("a re-anchored gene is annotated at the new place",
      [(int(f.location.start), int(f.location.end)) for f in cds_of(rec, "ND3")] == [(30, 39)],
      [str(f.location) for f in rec.features])

# 4. [20:80) replaced by 3 nt: what was inside or past the stretch moves
inside = feat("tRNA", 62, 77, product="tRNA-Leu")
over = feat("tRNA", 70, 90, product="tRNA-Ser")
after = feat("tRNA", 100, 110, product="tRNA-Gln")
rec = record(inside, over, after)
_apply_to_record(rec, "ND3", 20, 80, 1, "ATG", 5)
span = {f.qualifiers["product"][0]: (int(f.location.start), int(f.location.end))
        for f in rec.features if f.type == "tRNA"}
check("a feature inside the deletion does not point past it",
      span["tRNA-Leu"][0] >= 20 and span["tRNA-Leu"][1] <= 23, span["tRNA-Leu"])
check("a feature leaving the stretch starts inside the new one",
      20 <= span["tRNA-Ser"][0] <= 23 and span["tRNA-Ser"][1] == 33, span["tRNA-Ser"])
check("a feature downstream is shifted", span["tRNA-Gln"] == (43, 53), span["tRNA-Gln"])

# 5. a second edit that would break a CDS sharing bases with it
def two_genes():
    #        ND4L: 0..36, ND4: 30..66, sharing 6 nt
    seq = "ATG" + "GCT" * 9 + "ATGGCT" + "GCT" * 9 + "TAA"
    return SeqRecord(Seq(seq), id="m", features=[feat("CDS", 0, 36, gene="ND4L"),
                                                 feat("CDS", 30, len(seq), gene="ND4")])


rec = two_genes()
same = str(rec.seq[30:])
check("an edit that leaves the neighbour alone passes",
      _neighbour_regression(rec, "ND4", 30, len(rec.seq), 1, same, 5) == {})
bad = "TAA" + same[3:]        # a stop in the bases ND4L still reads
got = _neighbour_regression(rec, "ND4", 30, len(rec.seq), 1, bad, 5)
check("a new stop in the neighbour is reported", "ND4L" in got, got)
check("the record itself is not touched", str(rec.seq[30:]) == same)
rec = record(feat("CDS", 0, 60, gene="ND3"), feat("tRNA", 62, 77, product="tRNA-Leu"))
got = _neighbour_regression(rec, "ND3", 20, 80, 1, "ATG", 5)
check("a tRNA left without bases is reported", got.get("tRNA-Leu") == "removed", got)

print(f"\n{len(fails)} failure(s)")
sys.exit(1 if fails else 0)
