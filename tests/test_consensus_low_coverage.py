#!/usr/bin/env python3
"""Standalone test: low coverage never becomes a deletion, and gaps are not depth.

The column consensus dropped every column under min_depth, so a stretch no read
covered vanished from the middle of the CDS, and two bases plus two gaps passed
as four reads of coverage.

Needs MAFFT on the PATH.
"""
import random
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from mitocurator.local_consensus import _mafft_consensus

rng = random.Random(5)
gene = "".join(rng.choice("ACGT") for _ in range(300))
fails = []


def check(name, ok, detail=""):
    print(f"{'OK  ' if ok else 'FAIL'} {name}" + ("" if ok else f"  {detail}"))
    if not ok:
        fails.append(name)


with tempfile.TemporaryDirectory() as d:
    anchor = Path(d) / "region.fa"
    anchor.write_text(f">region_X\n{gene}\n")

    def consensus(reads, min_depth=5):
        cons, _c, _n, _s, unsupported = _mafft_consensus(
            reads, anchor, Path(d), 2, 0.5, 0.7, min_depth, 500)
        return cons, unsupported

    cons, unsupported = consensus([gene] * 6)
    check("full coverage", cons == gene and unsupported == [], (len(cons), unsupported))

    # 6 reads at each end, 1 over the middle 30 nt
    cons, unsupported = consensus([gene[:135]] * 6 + [gene[165:]] * 6 + [gene])
    check("an uncovered interior stretch keeps its length", len(cons) == 300, len(cons))
    check("and is N, reported as unsupported",
          cons[135:165] == "N" * 30 and unsupported == list(range(135, 165)),
          (cons[130:170], unsupported[:3], len(unsupported)))

    cons, unsupported = consensus([gene[30:270]] * 6)
    check("uncovered ends are trimmed", cons == gene[30:270] and unsupported == [],
          (len(cons), unsupported[:3]))

    # position 150: two reads with the base, two with a gap
    deleted = gene[:150] + gene[151:]
    cons, unsupported = consensus([gene] * 2 + [deleted] * 2, min_depth=4)
    check("two bases and two gaps are not four reads of depth",
          len(cons) == 300 and len(unsupported) == 1 and cons[unsupported[0]] == "N",
          (len(cons), unsupported))

    cons, unsupported = consensus([deleted] * 6)
    check("a deletion the reads show is still a deletion",
          len(cons) == 299 and unsupported == [], (len(cons), unsupported))

print(f"\n{len(fails)} failure(s)")
sys.exit(1 if fails else 0)
