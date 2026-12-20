"""benchmark/evaluate.py: edits_vs_truth must not anchor the origin inside a tandem repeat.

Gesiella jameensis (E1 control): V starts inside a ~317 nt tandem repeat, so the
first 50-mer of V occurs 16 times; the anchor landed on the wrong copy and an
identical, rotated molecule came out as +2848/-2848 nt.
"""
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "benchmark"))

from evaluate import align_to_truth, at_locus, edits_outside, edits_vs_truth  # noqa: E402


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


def test_indel_before_the_anchor_does_not_move_the_origin():
    rng = random.Random(13)
    unit = _seq(317, rng)
    v = unit * 8 + _seq(3000, rng) + unit * 8 + _seq(1500, rng)
    mol = v[:40] + "A" + v[40:]
    assert edits_vs_truth(v, mol) == [("insert", 40, 40, "A")]


def test_a_gene_is_restored_only_at_its_locus():
    rng = random.Random(17)
    v = _seq(3000, rng)
    gene = v[1000:1600]
    broken = v[:1300] + ("A" if v[1300] != "A" else "C") + v[1301:]
    assert at_locus(gene, 1000, align_to_truth(v, v[500:] + v[:500]), len(v))
    # A correct copy elsewhere does not restore the broken locus.
    assert not at_locus(gene, 1000, align_to_truth(v, broken + gene), len(v))


def test_inserted_bases_count_once():
    assert edits_outside([("insert", 500, 500, "ACG")], [(0, 100)]) == 3


def test_deletion_in_repeat_at_the_gene_start_keeps_the_gene():
    rnd = random.Random(7)
    left, gene, right = ("".join(rnd.choice("ACGT") for _ in range(n)) for n in (600, 200, 600))
    left, gene = left[:-4] + "GTTT", "TTAC" + gene[4:]     # T run across the gene start
    mol = left[:-1] + gene + right                         # one T of the run is missing
    assert at_locus(gene, 600, (0, mol, [("delete", 600, 601, "")]), len(left + gene + right))
    assert at_locus(gene, 600, align_to_truth(left + gene + right, mol), len(left + gene + right))
