#!/usr/bin/env python3
"""Standalone test for _rna_context and _snap_out_of_rna in local_consensus.

The repair places the candidate at start0 and the splice rewrites whatever that
span covers. _rna_context records where the gene lands relative to the RNA
features of the molecule — the ones the CDS annotator did not produce — and the
three situations that have to be told apart are the ones below: a gene sitting
between its two tRNAs, a tRNA predicted inside the gene, and a gene running into
a tRNA that is not inside it.

_snap_out_of_rna then slides the repair window out of a neighbour it reaches
into, and the cases that matter are the slide itself, on each side, and the three
refusals: a gene that does not fit between its neighbours, a slide that would
land on the opposite one, and a window running off the molecule.
"""

import sys
from pathlib import Path

from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

sys.path.insert(0, str(Path(__file__).parent.parent))
from mitocurator.local_consensus import _rna_context, _snap_out_of_rna


def record(feats: list[tuple[str, int, int, str]]) -> SeqRecord:
    rec = SeqRecord(Seq("A" * 4000), id="synth", name="synth")
    rec.annotations["molecule_type"] = "DNA"
    for name, s0, e0, ftype in feats:
        rec.features.append(SeqFeature(
            FeatureLocation(s0, e0, strand=1), type=ftype, qualifiers={"gene": [name]},
        ))
    return rec


def main() -> int:
    fails = []

    def check(label, cond, got):
        print(f"{'OK  ' if cond else 'FAIL'} {label}: {got}")
        if not cond:
            fails.append(label)

    # 1. Gene between two tRNAs, with slack at both ends.
    rec = record([("tRNA-Arg", 200, 266, "tRNA"),
                  ("tRNA-Gly", 700, 766, "tRNA"),
                  ("ND3",      300, 651, "CDS")])
    ctx = _rna_context(rec, 300, 651)
    check("gene between two tRNAs: gaps and space",
          ctx["rna_gap_5prime_nt"] == 34 and ctx["rna_gap_3prime_nt"] == 49
          and ctx["rna_space_nt"] == 434 and not ctx["rna_boundary_conflict"]
          and ctx["rna_nested_in_gene"] is None,
          f"5'={ctx['rna_gap_5prime_nt']} 3'={ctx['rna_gap_3prime_nt']} "
          f"space={ctx['rna_space_nt']} conflict={ctx['rna_boundary_conflict']}")

    # 2. tRNA predicted inside the gene — a spurious prediction inside the CDS,
    # not a limit: it comes out as nested and not as a neighbour. It is the
    # tRNA-Glu inside CYTB and the tRNA-Trp inside COX1 in the stingless bee contig.
    rec = record([("tRNA-Gln", 200, 266, "tRNA"),
                  ("tRNA-Glu", 900, 970, "tRNA"),
                  ("tRNA-Pro", 1600, 1666, "tRNA"),
                  ("CYTB",     400, 1543, "CDS")])
    ctx = _rna_context(rec, 400, 1543)
    check("tRNA inside the gene comes out as nested, not as a neighbour",
          ctx["rna_nested_in_gene"] == "tRNA-Glu:70"
          and ctx["rna_neighbour_5prime"] == "tRNA-Gln:266"
          and ctx["rna_neighbour_3prime"] == "tRNA-Pro:1600"
          and not ctx["rna_boundary_conflict"],
          f"nested={ctx['rna_nested_in_gene']} 5'={ctx['rna_neighbour_5prime']} "
          f"3'={ctx['rna_neighbour_3prime']} conflict={ctx['rna_boundary_conflict']}")

    # 3. Gene running 12 nt into the downstream tRNA, which is not inside it: the
    # case the flag exists to show (ND3 x tRNA-Gly in the stingless bee).
    rec = record([("tRNA-Arg", 200, 266, "tRNA"),
                  ("tRNA-Gly", 679, 744, "tRNA"),
                  ("ND3",      340, 691, "CDS")])
    ctx = _rna_context(rec, 340, 691)
    check("12 nt into the downstream tRNA raises the flag",
          ctx["rna_gap_3prime_nt"] == -12 and ctx["rna_boundary_conflict"]
          and ctx["rna_nested_in_gene"] is None,
          f"3'={ctx['rna_gap_3prime_nt']} conflict={ctx['rna_boundary_conflict']}")

    # 4. The slide: the same ND3 case, now with the whole window. The excision
    # runs 340..686 and the gene sits at 340..691, 12 nt inside tRNA-Gly. Sliding
    # 12 nt back, the gene abuts the tRNA (679) and the excision does not reach it.
    rec = record([("tRNA-Arg", 256, 323, "tRNA"),
                  ("tRNA-Gly", 679, 744, "tRNA"),
                  ("ND3",      340, 691, "CDS")])
    s0, e0, shift = _snap_out_of_rna(rec, 340, 686, 351)
    check("a 12 nt slide takes the window out of the downstream tRNA",
          (s0, e0, shift) == (328, 674, -12) and s0 + 351 == 679,
          f"start0={s0} end0={e0} slide={shift} gene end={s0 + 351}")

    # 5. The other side: a gene starting 8 nt inside the upstream tRNA.
    rec = record([("tRNA-Arg", 256, 323, "tRNA"),
                  ("tRNA-Asn", 900, 966, "tRNA"),
                  ("ND3",      315, 515, "CDS")])
    s0, e0, shift = _snap_out_of_rna(rec, 315, 515, 200)
    check("an 8 nt forward slide takes the window out of the upstream tRNA",
          (s0, e0, shift) == (323, 523, 8),
          f"start0={s0} end0={e0} slide={shift}")

    # 6. Refusal: the gene does not fit between the two neighbours, so no position
    # satisfies both ends and moving would only swap one problem for another.
    rec = record([("tRNA-Arg", 256, 323, "tRNA"),
                  ("tRNA-Gly", 650, 716, "tRNA"),
                  ("ND3",      340, 691, "CDS")])
    s0, e0, shift = _snap_out_of_rna(rec, 340, 686, 351)
    check("a gene that does not fit between the neighbours does not slide",
          (s0, e0, shift) == (340, 686, 0),
          f"start0={s0} end0={e0} slide={shift}")

    # 7. No conflict, nothing moves.
    rec = record([("tRNA-Arg", 200, 266, "tRNA"),
                  ("tRNA-Gly", 700, 766, "tRNA"),
                  ("ND3",      300, 651, "CDS")])
    s0, e0, shift = _snap_out_of_rna(rec, 300, 646, 351)
    check("no conflict, the coordinates stay as they were",
          (s0, e0, shift) == (300, 646, 0),
          f"start0={s0} end0={e0} slide={shift}")

    print()
    if fails:
        print("TEST FAILED:", ", ".join(fails))
        return 1
    print("TEST OK")
    return 0


if __name__ == "__main__":
    sys.exit(main())
