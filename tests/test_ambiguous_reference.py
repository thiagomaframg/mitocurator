#!/usr/bin/env python3
"""Standalone test: a reference protein with an ambiguous residue.

A reference GenBank with an ambiguous codon gives a protein with J (I or L), which
BLOSUM62 lacks. The alignment raised, and the boundary scan ended the whole run.

Criterion: the scan picks the same window as with the unambiguous reference, and
the matches are counted (J itself matches nothing).
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent))
from mitocurator.local_consensus import (_n_terminal_offset, _protein_matches,
                                         _scan_boundary_shifts)

PLAIN = "MFINRWLFSTNHKDIGTLYFIFGAWAGMVGTSLSLL"
AMBIG = PLAIN[:7] + "J" + PLAIN[8:]
CODON = {"A": "GCA", "D": "GAT", "F": "TTC", "G": "GGA", "H": "CAC", "I": "ATC",
         "K": "AAA", "L": "CTA", "M": "ATG", "N": "AAC", "R": "CGA", "S": "TCA",
         "T": "ACA", "V": "GTA", "W": "TGA", "Y": "TAC"}


def main() -> int:
    fails = []

    def check(label, cond, got):
        print(f"{'OK  ' if cond else 'FAIL'} {label}: {got}")
        if not cond:
            fails.append(label)

    gene = "".join(CODON[a] for a in PLAIN) + "TAA"
    consensus = "CCGCC" + gene + "CCGCC"
    plain = _scan_boundary_shifts(consensus, PLAIN, 5, 12, 0.2)
    check("control: unambiguous reference", plain is not None, plain and len(plain))

    for label, call, want in (
        ("matches are counted", lambda: _protein_matches(AMBIG, PLAIN), len(PLAIN) - 1),
        ("offset at the N terminus", lambda: _n_terminal_offset(AMBIG, PLAIN), 0),
        ("same window as the unambiguous reference",
         lambda: _scan_boundary_shifts(consensus, AMBIG, 5, 12, 0.2), plain),
    ):
        try:
            got = call()
        except Exception as exc:
            got = f"{type(exc).__name__}: {exc}"
        check(label, got == want, got if not isinstance(got, str) else got[:60])

    print()
    print("FAILED: " + ", ".join(fails) if fails else "ALL OK")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
