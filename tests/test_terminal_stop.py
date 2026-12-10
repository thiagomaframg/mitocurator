#!/usr/bin/env python3
"""Standalone test for _terminal_fix in local_consensus.

A base lost from a gene's stop codon leaves a CDS that reads cleanly and ends in
what looks like an incomplete stop. _terminal_fix takes the reads' sequence over a
window at the gene's 3' end and returns the CDS it gives — only when that ends the
gene in a complete stop inside the window and changes nothing past the stop. The
cases: the lost base on each strand, an annotation run on to the next in-frame
stop, a real incomplete stop (the reads agree with the assembly), and a difference
that lies past the stop; and the vote, which a repeat of varying length past the
stop must not split.
"""

import sys
from pathlib import Path

from Bio.Seq import Seq

sys.path.insert(0, str(Path(__file__).parent.parent))
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from collections import Counter

from mitocurator.local_consensus import _cut_outside_cds, _terminal_fix, _terminal_vote

CODE = 5
UP = "CCGCCGCCGCCGCCGCCGCC"                 # 20 nt before the gene
BODY = "ATG" + "GCTGCAGCC" * 10             # 93 nt, no stop in frame
DOWN = "CCGGCCGGCCGGCCGGCCGGCCGGCCGG"         # no TAA/TAG in any frame, nor after TA


def rc(s):
    return str(Seq(s).reverse_complement())


def main() -> int:
    fails = []

    def check(label, cond, got):
        print(f"{'OK  ' if cond else 'FAIL'} {label}: {got}")
        if not cond:
            fails.append(label)

    true_cds = BODY + "TAA"
    s0 = len(UP)

    # 1. Plus strand, the last A of TAA lost: the assembly gene ends in TA.
    asm = UP + BODY + "TA" + DOWN
    e0 = s0 + len(BODY) + 2
    w0, w1 = e0 - 30, e0 + 12
    reads = (UP + true_cds + DOWN)[w0:w1 + 1]
    fix = _terminal_fix(asm, s0, e0, 1, w0, w1, reads, CODE)
    check("plus: lost base restored",
          fix is not None and fix[2] == true_cds and fix[:2] == (s0, e0), fix and fix[:2])

    # 2. Minus strand, same defect on the reverse complement.
    mol_true = rc(UP + true_cds + DOWN)
    asm_m = rc(UP + BODY + "TA" + DOWN)
    s0m = len(DOWN)
    e0m = s0m + len(BODY) + 2
    w0m, w1m = s0m - 12, s0m + 30
    # The true molecule has the extra base inside the window: one base longer there.
    reads_m = mol_true[w0m:w1m + 1]
    fix = _terminal_fix(asm_m, s0m, e0m, -1, w0m, w1m, reads_m, CODE)
    check("minus: lost base restored",
          fix is not None and fix[2] == true_cds and fix[:2] == (s0m, e0m), fix and fix[:2])

    # 3. Annotation run on to the next in-frame stop, 12 nt past the true end
    # (TA + GCAGCA... then TAG): the reads' TAA ends the gene earlier.
    tail = "GCAGCAGCATAG"
    asm = UP + BODY + "TA" + tail[1:] + DOWN
    e0 = s0 + len(BODY) + 2 + len(tail) - 1
    w0, w1 = e0 - 30, e0 + 12
    reads = (UP + BODY + "TAA" + tail[1:] + DOWN)[w0:w1 + 1]
    fix = _terminal_fix(asm, s0, e0, 1, w0, w1, reads, CODE)
    check("annotation past the true stop is shortened",
          fix is not None and fix[2] == true_cds, fix and len(fix[2]))

    # 4. Real incomplete stop: the reads carry the same TA. No complete stop lands in
    # the window, so there is nothing to propose.
    asm = UP + BODY + "TA" + DOWN
    e0 = s0 + len(BODY) + 2
    w0, w1 = e0 - 30, e0 + 12
    fix = _terminal_fix(asm, s0, e0, 1, w0, w1, asm[w0:w1], CODE)
    check("real incomplete stop is left alone", fix is None, fix)

    # 5. The reads differ only past the stop: not this gene's end to fix.
    asm = UP + BODY + "TAA" + DOWN
    e0 = s0 + len(BODY) + 3
    w0, w1 = e0 - 30, e0 + 12
    reads = asm[w0:e0 + 5] + "T" + asm[e0 + 5:w1]
    fix = _terminal_fix(asm, s0, e0, 1, w0, w1, reads, CODE)
    check("difference past the stop is refused", fix is None, fix)

    # 7. The vote: a whole TAA lost before (TA)n, and the reads' (TA)n varies in
    # length. No window sequence reaches 0.70, but every read gives the same CDS;
    # the edit is the commonest voter that keeps the assembly's (TA)n.
    rep = "TA" * 12
    asm = UP + BODY + rep + DOWN
    e0 = s0 + len(BODY)
    w0, w1 = e0 - 30, e0 + 12
    def win(k):
        return (UP + BODY + "TAA" + "TA" * k + DOWN)[w0:w1 + 3 + 2 * (k - 12)]
    counts = Counter({win(12): 40, win(11): 25, win(13): 20, win(14): 15})
    vote = _terminal_vote(asm, s0, e0, 1, w0, w1, counts, CODE, 0.70)
    check("vote over a variable repeat past the stop",
          vote is not None and vote[0][2] == true_cds and vote[1] == win(12)
          and vote[3] == 100, vote and vote[2:])
    # The same reads split between two CDS ends: no majority, nothing proposed.
    counts = Counter({win(12): 50, asm[w0:w1]: 50})
    vote = _terminal_vote(asm, s0, e0, 1, w0, w1, counts, CODE, 0.70)
    check("split vote is refused", vote is None, vote)

    # 6. Where the reads are mapped on a circular molecule: the middle of the longest
    # stretch with no CDS, the wrap across the origin included, so no gene's window
    # touches the ends of the copy.
    def rec(n, spans):
        r = SeqRecord(Seq("A" * n), id="c")
        r.features = [SeqFeature(FeatureLocation(a, b, strand=1), type="CDS") for a, b in spans]
        return r
    cut = _cut_outside_cds(rec(2000, [(100, 500), (600, 900)]))
    check("cut in the gap across the origin", cut == 1500, cut)
    cut = _cut_outside_cds(rec(2000, [(0, 300), (1500, 1990)]))
    check("cut in an inner gap", cut == 900, cut)

    print()
    print("FAILED: " + ", ".join(fails) if fails else "ALL OK")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
