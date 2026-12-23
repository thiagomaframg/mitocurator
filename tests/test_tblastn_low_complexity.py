#!/usr/bin/env python3
"""ND6 of an AT-rich mitogenome, a low-complexity protein, anchors without SEG.

SEG masked most of the query, and ND6 of Bombus terrestris had no hit at 1e-3 in a
molecule that holds the gene with a run of Ns. With Illumina reads the search is
repeated without the filter. Checked with the reference protein used
there (B. longipennis, NC_057952.1): the span and strand of a copy with one residue in
six changed and 120 Ns, and that a shuffled protein, of the same composition, does not
anchor.
"""
import random
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent))
from mitocurator.utils import (ANCHOR_MIN_COV, ANCHOR_TBLASTN_EVALUE, _best_tblastn_coords,
                               _run_tblastn, best_hit_coverage)

ND6 = ("MKMKTLLILNFIMYMNLNINLMLIIYYFYMNIFNYPLKQLICLIFYIIYMTFNILIMKQNFSMNLYILMIIFISGILIMFSYFISL"
       "INKMKKKNNFSKMLILNLLIMLSMIFQIHQIKIILKHLNFNFHKNNKFKIIKNLYYKPNHLILLIIIIFLILMLIIMTKICYIKNKNL"
       "RTKKWKK")
CODON = dict(I="ATT", L="TTA", F="TTT", N="AAT", M="ATA", K="AAA", S="TCA", Y="TAT",
             T="ACA", Q="CAA", P="CCA", C="TGT", G="GGA", H="CAT", R="CGA", W="TGA")
rng = random.Random(3)


def main():
    absent = "".join(rng.sample(ND6, len(ND6)))
    own = "".join(rng.choice("ILFNMK") if i % 6 == 3 else a for i, a in enumerate(ND6))
    gene = "".join(CODON[a] for a in own)
    gene = gene[:352] + "N" * 120 + gene[472:]
    minus = gene.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]
    flank = lambda: "".join(rng.choices("ATGC", weights=[35, 35, 15, 15], k=1500))
    failures = []
    with tempfile.TemporaryDirectory() as d:
        d = Path(d)
        (d / "g.fa").write_text(f">m\n{flank()}{minus}{flank()}\n")
        for name, aa in (("present", ND6), ("absent", absent)):
            (d / "p.fa").write_text(f">q\n{aa}\n")
            tsv = d / f"{name}.tsv"
            _run_tblastn(d / "p.fa", d / "g.fa", 5, tsv, 1, ANCHOR_TBLASTN_EVALUE, seg=False)
            coords = _best_tblastn_coords(tsv, len(aa))
            if best_hit_coverage(tsv, len(aa)) < ANCHOR_MIN_COV:
                coords = None
            ok = coords == ((1500, 1500 + 3 * len(ND6), -1) if name == "present" else None)
            print(f"{'OK  ' if ok else 'FAIL'} {name}: {coords}")
            if not ok:
                failures.append(name)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
