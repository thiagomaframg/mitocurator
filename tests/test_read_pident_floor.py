#!/usr/bin/env python3
"""Standalone test: the read identity floor follows the assembly's distance from the reference.

A distant reference (G. jameensis against H. imbricata): the assembly's best tblastn
hit is 61% identical, the reads cluster at 58-64% with no density valley. At the
fixed 75% floor no read survives; at the anchor identity minus
READ_PIDENT_BELOW_ANCHOR_PP every read does.
"""
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent))
from mitocurator.local_consensus import (READ_PIDENT_BELOW_ANCHOR_PP, _anchor_pident,
                                         _find_pident_cutoff)

fails = []


def check(label, got, want):
    ok = got == want
    print(f"{'OK  ' if ok else 'FAIL'} {label}: {got} (want {want})")
    if not ok:
        fails.append(label)


tmp = Path(tempfile.mkdtemp(prefix="pidfloor_"))
anchor = tmp / "tblastn.tsv"  # format 6, 12 columns; the best bitscore wins
anchor.write_text("ND1\tctg\t45.0\t80\t0\t0\t1\t80\t100\t340\t1e-5\t60\n"
                  "ND1\tctg\t61.8\t283\t0\t0\t1\t283\t500\t1349\t1e-90\t350\n")
check("anchor identity is the best hit's", _anchor_pident(anchor), 61.8)
check("no anchor file", _anchor_pident(tmp / "missing.tsv"), None)

hits = tmp / "hits_vs_reads.tsv"  # reads format: 10 columns
hits.write_text("".join(f"ND1\tread{i}\t{58 + (i % 7):.1f}\t280\t1\t280\t1\t840\t1e-80\t300\n"
                        for i in range(60)))
cut75, _, _ = _find_pident_cutoff(hits, 75.0)
floor = min(75.0, _anchor_pident(anchor) - READ_PIDENT_BELOW_ANCHOR_PP)
cut_rel, _, _ = _find_pident_cutoff(hits, floor)
pidents = [58 + (i % 7) for i in range(60)]
check("fixed floor keeps no read", sum(p >= cut75 for p in pidents), 0)
check("relative floor keeps every read", sum(p >= cut_rel for p in pidents), 60)

print(f"\n{'ALL OK' if not fails else f'{len(fails)} FAIL'}")
sys.exit(1 if fails else 0)
