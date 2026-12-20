#!/usr/bin/env python3
"""Standalone test for _truncated_stop_check in local_consensus.

A CDS annotated up to its last sense codon, with only T or TA before the next
RNA, ends in that truncated stop; no refinement trigger sees it. Criterion: the
annotation takes those bases on both strands, only in apply mode, with the
evidence in the audit entry and no base changed; every other CDS is left alone —
one with a stop, a complete stop right after it, a gap the T/TA does not fill
exactly, no RNA there, a partial 3' end, a join, or a gene another entry of the
run already speaks for. The last cases go through repair_cds_local_consensus and
the report built from the run's files.
"""
import csv
import json
import sys
import tempfile
from pathlib import Path

from Bio.Seq import Seq
from Bio.SeqFeature import (AfterPosition, BeforePosition, CompoundLocation,
                            FeatureLocation, SeqFeature)
from Bio.SeqRecord import SeqRecord

sys.path.insert(0, str(Path(__file__).parent.parent))
from mitocurator.local_consensus import _truncated_stop_check, repair_cds_local_consensus
from mitocurator.report import _last_run_entries
from mitocurator.utils import incomplete_stop

CODE = 2
BODY = "ATG" + "GCC" * 30            # 93 nt, no stop
failures = []


def check(label, cond, got):
    print(f"{'OK  ' if cond else 'FAIL'} {label}: {got}")
    if not cond:
        failures.append(label)


def molecule(cds_nt, after="T", strand=1, neighbour="tRNA", partial=False):
    """CDS, the bases `after` it, then a 70 nt RNA (G...); mirrored on the minus strand."""
    body = "C" * 20 + cds_nt + after + "G" * 70 + "C" * 20
    n = len(body)
    s, e = 20, 20 + len(cds_nt)
    r0 = e + len(after)
    r1 = r0 + 70
    if strand == -1:
        body = str(Seq(body).reverse_complement())
        s, e, r0, r1 = n - e, n - s, n - r1, n - r0
    loc = FeatureLocation(s, e, strand)
    if partial:
        loc = FeatureLocation(s, AfterPosition(e), 1) if strand == 1 \
            else FeatureLocation(BeforePosition(s), e, -1)
    rec = SeqRecord(Seq(body), id="m")
    rec.features = [SeqFeature(loc, type="CDS", qualifiers={"gene": ["ND4"]}),
                    SeqFeature(FeatureLocation(r0, r1, strand), type=neighbour,
                               qualifiers={"product": ["tRNA-His"]})]
    return rec


def run(rec, mode="apply", selected=None, reported=()):
    before = str(rec.seq), str(rec.features[0].location)
    entries, rows = _truncated_stop_check(rec, CODE, mode, selected, {}, set(reported))
    check_seq = str(rec.seq) == before[0]
    if not check_seq:
        failures.append("sequence changed")
    return entries, rows, str(rec.features[0].location) != before[1]


for strand in (1, -1):
    for tail in ("T", "TA"):
        rec = molecule(BODY, tail, strand)
        entries, rows, moved = run(rec)
        f = rec.features[0]
        check(f"{tail} flush against the tRNA is annotated, strand {strand:+d}",
              moved and str(f.extract(rec.seq)) == BODY + tail
              and incomplete_stop(rec, f, CODE) == tail
              and [e["action"] for e in entries] == ["APPLIED"] and len(rows) == 1,
              (str(f.location), [e["action"] for e in entries]))

rec = molecule(BODY, "T")
entries, _, moved = run(rec)
e = entries[0]
check("the entry records the evidence",
      e["problem"] == "TRUNCATED_STOP_UNANNOTATED" and e["gene"] == "ND4"
      and e["evidence"]["added_nt"] == "T" and e["evidence"]["neighbour"] == "tRNA-His"
      and e["evidence"]["old_coords"] != e["evidence"]["new_coords"]
      and e["candidate"]["terminal_stop"] == "incomplete (T)"
      and e["candidate"]["length_nt"] == len(BODY) + 1,
      (e["problem"], e["evidence"], e["candidate"]["terminal_stop"]))

for mode, selected, action in (("suggest", None, "SUGGEST"), ("diagnose", None, "DIAGNOSE_ONLY"),
                               ("apply", {"COX1"}, "NOT_SELECTED")):
    entries, _, moved = run(molecule(BODY, "T"), mode, selected)
    check(f"{action} leaves the record alone",
          not moved and [e["action"] for e in entries] == [action],
          (moved, [e["action"] for e in entries]))
entries, _, moved = run(molecule(BODY, "T"), "apply", {"ND4"})
check("a selected gene is applied", moved and entries[0]["action"] == "APPLIED", moved)

for label, rec in (
        ("a CDS ending in a stop", molecule(BODY + "TAA", "T")),
        ("a CDS already ending in T", molecule(BODY + "T", "")),
        ("an internal stop", molecule("ATG" + "GCC" * 10 + "TAA" + "GCC" * 19, "T")),
        ("a length that is not a multiple of 3", molecule(BODY + "GC", "T")),
        ("a complete stop right after", molecule(BODY, "TAA" + "CC")),
        ("a gap of three bases", molecule(BODY, "CCT")),
        ("bases that are not T or TA", molecule(BODY, "C")),
        ("TT before the RNA", molecule(BODY, "TT")),
        ("no gap", molecule(BODY, "")),
        ("a CDS, not an RNA, next to it", molecule(BODY, "T", neighbour="CDS")),
        ("a partial 3' end, plus", molecule(BODY, "T", 1, partial=True)),
        ("a partial 3' end, minus", molecule(BODY, "T", -1, partial=True))):
    entries, _, moved = run(rec)
    check(f"left alone: {label}", not moved and not entries, [e["action"] for e in entries])

rec = molecule(BODY, "T")
rec.features[0].location = CompoundLocation([FeatureLocation(20, 50, 1), FeatureLocation(50, 113, 1)])
entries, _, moved = run(rec)
check("left alone: a join", not moved and not entries, entries)
entries, _, moved = run(molecule(BODY, "T"), reported={"ND4"})
check("left alone: a gene another entry speaks for", not moved and not entries, entries)

# Through the step itself (no reads, no problem flagged), and the report's reading of it.
for mode in ("apply", "suggest"):
    tmp = Path(tempfile.mkdtemp(prefix="truncated_stop_"))
    rec = molecule(BODY, "T")
    config = {"project": {"genetic_code": CODE}, "input": {}, "reads": {},
              "local_consensus": {"apply_genes": "all", "apply_without_review": True}}
    entries = repair_cds_local_consensus(config, rec, [], tmp, mode=mode)
    lc = tmp / "05_local_consensus"
    log = [json.loads(x) for x in open(lc / "audit_log.jsonl")]
    summ = list(csv.DictReader(open(lc / "summary.tsv"), delimiter="\t"))
    action = "APPLIED" if mode == "apply" else "SUGGEST"
    check(f"step in {mode}: logged, summarised, record {'changed' if mode == 'apply' else 'kept'}",
          [(x["problem"], x["action"]) for x in log] == [("TRUNCATED_STOP_UNANNOTATED", action)]
          and [r["gene"] for r in summ] == ["ND4"] and entries == log
          and (len(rec.features[0].location) == len(BODY) + (mode == "apply")),
          (log and log[0]["action"], len(rec.features[0].location)))

# A gene with a refusal and a truncated stop in the same run keeps both in the report.
lc = Path(tempfile.mkdtemp(prefix="truncated_stop_report_"))
two = [{"gene": "ND4", "problem": "COORD_SHIFT", "action": "REJECTED_NO_BOUNDARY_FIT"},
       {"gene": "ND4", "problem": "TRUNCATED_STOP_UNANNOTATED", "action": "SUGGEST"}]
(lc / "audit_log.jsonl").write_text("".join(json.dumps(x) + "\n" for x in two))
(lc / "summary.tsv").write_text("gene\tproblem\n" + "".join(f"{x['gene']}\t{x['problem']}\n" for x in two))
got = [x["problem"] for x in _last_run_entries(lc)]
check("report keeps both entries of a gene", got == [x["problem"] for x in two], got)

print(f"\n{'TEST OK' if not failures else 'TEST FAILED'}")
sys.exit(len(failures) > 0)
