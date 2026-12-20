#!/usr/bin/env python3
"""Standalone test: apply writes only what was asked for and reviewed.

apply used to write every candidate that passed the gates when apply_genes was
absent or empty, and a gene name approved whatever candidate the apply run rebuilt.
No external tool needed.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from mitocurator.local_consensus import (_candidate_id, _decide, apply_approval)

fails = []


def check(name, ok, detail=""):
    print(f"{'OK  ' if ok else 'FAIL'} {name}" + ("" if ok else f"  {detail}"))
    if not ok:
        fails.append(name)


def refused(lc, mode="apply"):
    try:
        apply_approval({"local_consensus": lc}, mode)
    except ValueError:
        return True
    return False


check("unknown mode refused", refused({}, "typo"))
check("apply without apply_genes refused", refused({"apply_without_review": True}))
check("apply without approvals refused", refused({"apply_genes": "all"}))
check("suggest needs neither", not refused({}, "suggest"))
check("waived review", apply_approval(
    {"local_consensus": {"apply_genes": "all", "apply_without_review": True}}, "apply")
    == (None, None))

cid = _candidate_id("COX1", 1, "ATGTGATAA", "ATGTGGTAA")
check("id is stable and reads as a string",
      cid == _candidate_id("cox1", 1, "atgtgataa", "atgtggtaa") and cid.startswith("c"), cid)
for label, other in (("another sequence", _candidate_id("COX1", 1, "ATGTGATAA", "ATGTGATAA")),
                     ("another strand", _candidate_id("COX1", -1, "ATGTGATAA", "ATGTGGTAA")),
                     ("another span", _candidate_id("COX1", 1, "ATGTGATA", "ATGTGGTAA")),
                     ("another gene", _candidate_id("COX2", 1, "ATGTGATAA", "ATGTGGTAA"))):
    check(f"{label} changes the id", other != cid)

genes, approved = apply_approval({"local_consensus": {
    "apply_genes": [], "approved_candidates": [cid]}}, "apply")
check("an empty gene list approves nothing",
      _decide("apply", "COX1", cid, genes, approved) == "NOT_SELECTED")
genes, approved = apply_approval({"local_consensus": {
    "apply_genes": ["COX1"], "approved_candidates": [cid]}}, "apply")
check("the reviewed candidate is applied",
      _decide("apply", "COX1", cid, genes, approved) == "APPLIED")
check("another candidate of the same gene is not",
      _decide("apply", "COX1", _candidate_id("COX1", 1, "ATGTGATAA", "ATGTGGTAG"),
              genes, approved) == "NOT_APPROVED")
check("diagnose never suggests", _decide("diagnose", "COX1", cid, None, None)
      == "DIAGNOSE_ONLY")

print(f"\n{len(fails)} failure(s)")
sys.exit(1 if fails else 0)
