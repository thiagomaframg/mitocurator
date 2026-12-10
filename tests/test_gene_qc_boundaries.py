#!/usr/bin/env python3
"""Standalone test for the CDS boundary flags of gene_qc.

A CDS cut at a codon edge is a multiple of three with no internal stop, so the
translation checks call it OK although it has no stop codon; a first codon that
cannot start a gene was never looked at; and a CDS read on into the next RNA until
a full stop looks complete.

Criterion: both are reported, on both strands, with the codon table of the
project's genetic code; a truncated stop (T/TA flush against the next gene) and
an end the annotation declares partial (< or >) are not flagged; a CDS the older
rules already flag keeps its hint; the record is left untouched. A full stop 4-30
nt inside a same-strand RNA, with a T/TA stop in frame before it, is flagged with
the position of that stop; the smallest such overlap decides.
"""
import sys
from pathlib import Path

from Bio.Seq import Seq
from Bio.SeqFeature import (AfterPosition, BeforePosition, ExactPosition,
                            FeatureLocation, SeqFeature)
from Bio.SeqRecord import SeqRecord

sys.path.insert(0, str(Path(__file__).parent.parent))
from mitocurator.gene_qc import summarize_features

BODY = "GCC" * 30
failures = []


def check(label, cond, got):
    print(f"{'OK  ' if cond else 'FAIL'} {label}: {got}")
    if not cond:
        failures.append(label)


def qc(cds_nt, code=5, strand=1, partial=(), overlaps=(0,), rna_other_strand=False):
    """QC row of a CDS followed by one tRNA per overlap, each starting that many nt
    before the CDS end; partial lists the open ends, "5" and "3"."""
    body = "C" * 20 + cds_nt + "G" * 70 + "C" * 20
    n = len(body)
    s, e = 20, 20 + len(cds_nt)
    rnas = [(e - k, e - k + 70) for k in overlaps]
    if strand == -1:
        body = str(Seq(body).reverse_complement())
        s, e = n - e, n - s
        rnas = [(n - t1, n - t0) for t0, t1 in rnas]
    low, high = ("5", "3") if strand == 1 else ("3", "5")
    loc = FeatureLocation(BeforePosition(s) if low in partial else ExactPosition(s),
                          AfterPosition(e) if high in partial else ExactPosition(e),
                          strand=strand)
    rec = SeqRecord(Seq(body), id="m")
    rec.features = [SeqFeature(loc, type="CDS", qualifiers={"gene": ["COX3"]})] + [
        SeqFeature(FeatureLocation(t0, t1, strand=-strand if rna_other_strand else strand),
                   type="tRNA", qualifiers={"product": ["tRNA-Ile"]}) for t0, t1 in rnas]
    before = (str(rec.seq), [str(f.location) for f in rec.features])
    row = summarize_features(rec, code).iloc[0]
    assert before == (str(rec.seq), [str(f.location) for f in rec.features])
    return row


def verdict(row):
    return row["status"], row["decision_hint"], row["comment"]


for strand in (1, -1):
    tag = "+" if strand == 1 else "-"
    r = qc("ATG" + BODY + "TAA", strand=strand)
    check(f"start and stop in place, strand {tag}", verdict(r) == ("OK", "OK", "."), verdict(r))
    r = qc("ATG" + BODY + "GCC", strand=strand)
    check(f"no stop, multiple of three, strand {tag}",
          r["status"] == "PROBLEM" and r["decision_hint"] == "CHECK_TERMINAL_STOP"
          and r["terminal_stop"] == "no" and "no stop codon" in r["comment"], verdict(r))
    r = qc("GTT" + BODY + "TAA", strand=strand)
    check(f"invalid start, strand {tag}",
          r["status"] == "PROBLEM" and r["decision_hint"] == "CHECK_START_CODON"
          and "GTT" in r["comment"], verdict(r))
    r = qc("GTT" + BODY + "GCC", strand=strand)
    check(f"both ends wrong: stop hint, both in the comment, strand {tag}",
          r["decision_hint"] == "CHECK_TERMINAL_STOP" and "no stop codon" in r["comment"]
          and "GTT" in r["comment"], verdict(r))
    r = qc("ATG" + BODY + "T", strand=strand)
    check(f"truncated stop flush against the tRNA is OK, strand {tag}",
          verdict(r) == ("OK", "OK", "."), verdict(r))
    r = qc("GTT" + BODY + "GCC", strand=strand, partial=("5",))
    check(f"partial 5' end: start not checked, strand {tag}",
          r["decision_hint"] == "CHECK_TERMINAL_STOP" and "GTT" not in r["comment"], verdict(r))
    r = qc("GTT" + BODY + "GCC", strand=strand, partial=("3",))
    check(f"partial 3' end: stop not checked, strand {tag}",
          r["decision_hint"] == "CHECK_START_CODON" and "no stop" not in r["comment"], verdict(r))
    r = qc("GTT" + BODY + "GCC", strand=strand, partial=("5", "3"))
    check(f"partial at both ends is OK, strand {tag}", verdict(r) == ("OK", "OK", "."), verdict(r))

# The start codons come from the genetic code: TTG starts a gene in code 5, not in code 2.
r5, r2 = qc("TTG" + BODY + "TAA", code=5), qc("TTG" + BODY + "TAA", code=2)
check("TTG under code 5 and code 2",
      r5["status"] == "OK" and r2["decision_hint"] == "CHECK_START_CODON",
      (verdict(r5), verdict(r2)))

r = qc("ATG" + BODY + "TAA" + BODY)
check("internal stop keeps its hint, the missing stop goes to the comment",
      r["decision_hint"] == "CHECK_INTERNAL_STOP" and "no stop codon" in r["comment"], verdict(r))

# Full stop read inside the next RNA. HEAD is 93 nt, in frame.
HEAD = "ATG" + BODY
for strand in (1, -1):
    tag = "+" if strand == 1 else "-"
    for stop, tail in (("T", "CCTAA"), ("TA", "CTAA")):
        k = len(tail)
        nt = HEAD + stop + tail
        r = qc(nt, strand=strand, overlaps=(k,))
        # 20 nt of flank on each side: the T/TA ends at 20 + len(HEAD + stop), mirrored on "-".
        cut_end = 20 + len(HEAD + stop)
        pos = cut_end if strand == 1 else len(nt) + 110 - cut_end + 1
        check(f"{k} nt into the tRNA after a {stop}, strand {tag}",
              r["status"] == "PROBLEM" and r["decision_hint"] == "CHECK_STOP_OVERRUN"
              and f"runs {k} nt into tRNA:tRNA-Ile" in r["comment"]
              and f"position {pos} would leave a {stop} stop" in r["comment"], verdict(r))
    nt = HEAD + "TCCTAA"
    r = qc(nt, strand=strand, overlaps=(5,), partial=("3",))
    check(f"partial 3' end: overlap not judged, strand {tag}", verdict(r) == ("OK", "OK", "."), verdict(r))
    r = qc(nt, strand=strand, overlaps=(5,), rna_other_strand=True)
    check(f"tRNA on the other strand, strand {tag}", verdict(r) == ("OK", "OK", "."), verdict(r))
    r = qc("GTT" + nt[3:], strand=strand, overlaps=(5,))
    check(f"invalid start and overlap: start hint, both in the comment, strand {tag}",
          r["decision_hint"] == "CHECK_START_CODON" and "GTT" in r["comment"]
          and "runs 5 nt" in r["comment"], verdict(r))

r = qc(HEAD + "TAA", overlaps=(2,))
check("2 nt overlap is left alone", verdict(r) == ("OK", "OK", "."), verdict(r))
r = qc(HEAD + "GCCTAA", overlaps=(5,))
check("no T/TA before the tRNA", verdict(r) == ("OK", "OK", "."), verdict(r))
r = qc(HEAD + "T" + "C" * 29 + "TAA", overlaps=(32,))
check("overlap beyond 30 nt", verdict(r) == ("OK", "OK", "."), verdict(r))
r = qc(HEAD + "TCCTAA", overlaps=(5, 2))
check("the smallest overlap with a T/TA decides", verdict(r) == ("OK", "OK", "."), verdict(r))

print(f"\n{'TEST OK' if not failures else 'TEST FAILED'}")
sys.exit(len(failures) > 0)
