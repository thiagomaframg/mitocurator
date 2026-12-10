"""benchmark/evaluate.py: edits_vs_truth must not anchor the origin inside a tandem repeat.

Gesiella jameensis (E1 control): V starts inside a ~317 nt tandem repeat, so the
first 50-mer of V occurs 16 times; the anchor landed on the wrong copy and an
identical, rotated molecule came out as +2848/-2848 nt.
"""
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "benchmark"))

from evaluate import edits_vs_truth  # noqa: E402


def _seq(n, rng):
    return "".join(rng.choice("ACGT") for _ in range(n))


def test_rotated_copy_with_repeat_at_origin_has_no_edits():
    rng = random.Random(7)
    unit = _seq(317, rng)
    v = unit * 8 + _seq(3000, rng) + unit * 8 + _seq(1500, rng)
    mol = v[2848:] + v[:2848]
    assert edits_vs_truth(v, mol) == []


def test_single_indel_is_reported_once():
    rng = random.Random(11)
    unit = _seq(317, rng)
    v = unit * 8 + _seq(3000, rng) + unit * 8 + _seq(1500, rng)
    p = len(unit) * 8 + 1000
    edited = v[:p] + "A" + v[p:]
    mol = edited[2848:] + edited[:2848]
    edits = edits_vs_truth(v, mol)
    assert len(edits) == 1 and edits[0][0] == "insert" and edits[0][3] == "A"
