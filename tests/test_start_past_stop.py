#!/usr/bin/env python3
"""Standalone test for _start_past_upstream_stop in local_consensus.

An annotator can start a gene a few codons early, upstream of a real stop. When
every internal stop lies before the codon where the reference protein's tblastn hit
begins, the gene starts at the first start codon after the last of them. The cases:
each strand, no start codon between the stop and the hit, a stop inside the hit, too
few codons from the new start to the hit for the reference residues before it, a
hit out of the CDS's frame, and the CDS feature moved without touching others.
"""

import sys
import tempfile
from pathlib import Path

from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

sys.path.insert(0, str(Path(__file__).parent.parent))
from mitocurator.local_consensus import _move_cds_start, _start_past_upstream_stop

CODE = 5
UP = "CCGCCGCCGCCGCCGCCGCC"                       # 20 nt before the gene
LEAD = "ATT" + "TAT" * 4 + "TAA" + "TTA" + "TAT" + "TGA"   # ATT ... TAA (codon 6) ... TGA = W
BODY = "ATG" + "GCTGCAGCC" * 30 + "TAA"          # the real gene, from its ATG
DOWN = "CCGGCCGGCCGGCCGGCCGG"


def rc(s):
    return str(Seq(s).reverse_complement())


def tsv(sstart, send, qstart=5):
    f = tempfile.NamedTemporaryFile("w", suffix=".tsv", delete=False)
    f.write(f"ND4\tc\t80.0\t90\t0\t0\t{qstart}\t95\t{sstart}\t{send}\t1e-30\t200\n")
    f.close()
    return Path(f.name)


def main() -> int:
    fails = []

    def check(label, cond, got):
        print(f"{'OK  ' if cond else 'FAIL'} {label}: {got}")
        if not cond:
            fails.append(label)

    mol = UP + LEAD + BODY + DOWN
    s0, e0 = len(UP), len(UP) + len(LEAD) + len(BODY)
    atg = s0 + len(LEAD)
    # The hit begins 4 codons into the real gene (1-based sstart).
    hit = tsv(atg + 12 + 1, e0 - 3)
    got = _start_past_upstream_stop(mol, s0, e0, 1, hit, CODE)
    check("plus: start moved to the ATG after the stop",
          got is not None and got[:2] == (atg, e0) and mol[got[0]:got[0] + 3] == "ATG"
          and mol[got[4]:got[5]] == "TAATTATATTGAATG", got)

    m = rc(mol)
    n = len(m)
    ms0, me0 = n - e0, n - s0
    hit = tsv(n - (atg + 12), n - e0 + 3 + 1)    # minus strand: sstart > send
    got = _start_past_upstream_stop(m, ms0, me0, -1, hit, CODE)
    check("minus: start moved to the ATG after the stop",
          got is not None and got[:2] == (ms0, n - atg)
          and rc(m[got[4]:got[5]]) == "TAATTATATTGAATG", got)

    # No start codon of the code between the stop and the hit: nothing proposed.
    lead2 = "ATT" + "TAT" * 4 + "TAA" + "TTA" + "TAT" + "TGA"
    body2 = "GCT" + "GCTGCAGCC" * 30 + "TAA"
    mol2 = UP + lead2 + body2 + DOWN
    e2 = len(UP) + len(lead2) + len(body2)
    hit = tsv(len(UP) + len(lead2) + 3 + 1, e2 - 3)
    check("no start codon before the hit", _start_past_upstream_stop(mol2, s0, e2, 1, hit, CODE)
          is None, None)

    # The stop lies inside the hit: a defect in the gene, not an early start.
    hit = tsv(s0 + 3 + 1, e0 - 3)
    check("stop inside the hit is left to the repair",
          _start_past_upstream_stop(mol, s0, e0, 1, hit, CODE) is None, None)

    # The hit begins at reference residue 30, but only 4 codons separate it from the
    # ATG: 25 residues unaccounted for, as when a frameshift upstream of the stop put
    # that stretch out of frame. Left to the repair.
    hit = tsv(atg + 12 + 1, e0 - 3, qstart=30)
    check("reference residues before the hit not held by the new start",
          _start_past_upstream_stop(mol, s0, e0, 1, hit, CODE) is None, None)

    # A hit out of the CDS's frame says nothing about its codons.
    hit = tsv(atg + 13 + 1, e0 - 3)
    check("hit out of frame", _start_past_upstream_stop(mol, s0, e0, 1, hit, CODE) is None,
          None)

    rec = SeqRecord(Seq(mol), id="c")
    nd4 = SeqFeature(FeatureLocation(s0, e0, strand=1), type="CDS", qualifiers={"gene": ["ND4"]})
    other = SeqFeature(FeatureLocation(s0, e0, strand=1), type="CDS", qualifiers={"gene": ["ND5"]})
    rec.features = [nd4, other]
    _move_cds_start(rec, "ND4", s0, e0, atg, e0)
    check("only the gene's CDS moves",
          (int(nd4.location.start), int(other.location.start)) == (atg, s0),
          (int(nd4.location.start), int(other.location.start)))

    print()
    print("FAILED: " + ", ".join(fails) if fails else "ALL OK")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
