#!/usr/bin/env python3
"""Standalone test for _full_stop_after in local_consensus.

The consensus comes out in whole codons and tends to end at the last sense codon,
so a repaired CDS lost its stop: the TAA stayed in the assembly right after the
candidate (B. terrestris COX1, applied at 1557 nt for 1560). _full_stop_after
returns that codon, read in the gene's direction, so it goes back into the gene.

Cases: a stop after the window on each strand; a sense codon there (nothing to
take); and a stop that reaches into a tRNA, which is not taken — a CDS does not
run through a tRNA, that is the T/TA case of _incomplete_stop_to_rna.
"""
import sys
from pathlib import Path

from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

sys.path.insert(0, str(Path(__file__).parent.parent))
from mitocurator.local_consensus import _full_stop_after

CODE = 5
SENSE = "ATG" + "GCC" * 30          # 93 nt, no stop


def record(seq: str, trna: tuple[int, int] | None = None) -> SeqRecord:
    rec = SeqRecord(Seq(seq), id="synth")
    if trna:
        rec.features.append(SeqFeature(FeatureLocation(*trna, strand=1), type="tRNA",
                                       qualifiers={"gene": ["tRNA-Lys"]}))
    return rec


def main() -> int:
    fails = []

    def check(label, got, want):
        ok = got == want
        print(f"{'OK  ' if ok else 'FAIL'} {label}: {got!r} (want {want!r})")
        if not ok:
            fails.append(label)

    pad = "C" * 50
    # Plus strand: window [50, 143), TAA right after it.
    rec = record(pad + SENSE + "TAA" + pad)
    check("plus, TAA after the window", _full_stop_after(rec, 50, 143, 1, CODE), "TAA")
    # Minus strand: the gene's 3' end is the window start; the stop sits before it.
    minus = str(Seq(SENSE + "TAG").reverse_complement())        # CTA + rc(SENSE)
    rec = record(pad + minus + pad)
    check("minus, TAG before the window", _full_stop_after(rec, 53, 146, -1, CODE), "TAG")
    # A sense codon after the window.
    rec = record(pad + SENSE + "GCC" + pad)
    check("sense codon after the window", _full_stop_after(rec, 50, 143, 1, CODE), None)
    # The TAA reaches into a tRNA starting one base after the window.
    rec = record(pad + SENSE + "TAA" + pad, trna=(144, 190))
    check("stop running into a tRNA", _full_stop_after(rec, 50, 143, 1, CODE), None)
    # Genetic code from the argument: AGA is a stop in code 2, not in code 5.
    rec = record(pad + SENSE + "AGA" + pad)
    check("AGA, code 5", _full_stop_after(rec, 50, 143, 1, 5), None)
    check("AGA, code 2", _full_stop_after(rec, 50, 143, 1, 2), "AGA")
    # A stop that starts before the next RNA and shares 1-2 nt with it is the
    # gene's (V. berus ND4 AGG into tRNA-His; A. platyrhynchos ND1 AGG into tRNA-Ile).
    rec = record(pad + SENSE + "AGG" + pad, trna=(145, 190))
    check("AGG, 1 nt into a tRNA", _full_stop_after(rec, 50, 143, 1, 2), "AGG")
    rec = record(pad + SENSE + "AGG" + pad, trna=(144, 190))
    check("AGG, 2 nt into a tRNA", _full_stop_after(rec, 50, 143, 1, 2), "AGG")
    # Wholly inside the tRNA, or with only T/TA before it (the truncated stop's case).
    rec = record(pad + SENSE + "AGG" + pad, trna=(143, 190))
    check("AGG wholly inside a tRNA", _full_stop_after(rec, 50, 143, 1, 2), None)
    rec = record(pad + SENSE + "TAA" + pad, trna=(145, 190))
    check("TAA with TA before a tRNA", _full_stop_after(rec, 50, 143, 1, CODE), None)
    # An RNA on the other strand does not stop a CDS (COX1 AGA/AGG over tRNA-Ser).
    rec = record(pad + SENSE + "TAA" + pad)
    rec.features.append(SeqFeature(FeatureLocation(130, 190, strand=-1), type="tRNA",
                                   qualifiers={"gene": ["tRNA-Ser"]}))
    check("TAA over a tRNA on the other strand", _full_stop_after(rec, 50, 143, 1, CODE), "TAA")
    # An RNA across the origin is two parts at the ends, not the whole molecule.
    rec = record(pad + SENSE + "TAA" + pad)
    n = len(rec.seq)
    rec.features.append(SeqFeature(FeatureLocation(n - 10, n, strand=1)
                                   + FeatureLocation(0, 10, strand=1), type="tRNA",
                                   qualifiers={"gene": ["tRNA-Tyr"]}))
    check("tRNA across the origin, far from the stop", _full_stop_after(rec, 50, 143, 1, CODE), "TAA")

    print(f"\n{'ALL OK' if not fails else f'{len(fails)} FAIL'}")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
