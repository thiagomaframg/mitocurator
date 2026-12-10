#!/usr/bin/env python3
"""Standalone test for the tblastn coordinate QC in gene_qc.

Builds a synthetic molecule whose annotation is wrong in a controlled way and
checks that cds_coordinate_qc reports each kind of deviation: exact boundaries,
a shifted boundary, a truncated gene, a gene annotated on a duplicated copy, a
gene of the reference missing from the annotation, a pair of CDS overlapping
beyond the canonical arrangement, and the two directions of the flanking-feature
evidence -- the neighbour corroborating the reference hit against the annotation
and the other way round.

Also covers the clamp that pulls an extrapolated span out of a flanking tRNA and
its refusal when that would cut the span in half,
the case where aligned sequence invades one instead and the neighbour then
corroborates the annotation, and the rule that a CDS does not run through a tRNA: a gene annotated
past a real tRNA on either strand has to be flagged and arbitrated against that
tRNA, while a spurious tRNA predicted inside a gene the reference hit covers
whole must not shorten it.
"""

import random
import sys
import tempfile
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

sys.path.insert(0, str(Path(__file__).parent.parent))
from mitocurator.gene_qc import cds_coordinate_qc

CODE  = 5            # invertebrate mito, as in the stingless bee
rng   = random.Random(11)
STOPS = {"TAA", "TAG"}


def orf(n_codons: int) -> str:
    """Coding sequence of n_codons sense codons plus a terminal stop."""
    codons = []
    while len(codons) < n_codons:
        c = "".join(rng.choices("ATGC", weights=[35, 35, 15, 15], k=3))
        if c not in STOPS:
            codons.append(c)
    return "".join(codons) + "TAA"


def spacer(n: int) -> str:
    return "".join(rng.choices("AT", k=n))


def degrade(seq: str, rate: float = 0.15) -> str:
    """Diverged copy of a gene, as a NUMT or a mis-assembled duplicate would be."""
    return "".join(rng.choice([x for x in "ACGT" if x != b]) if rng.random() < rate else b
                   for b in seq)


def genbank(path: Path, seq: str, feats: list[tuple[str, int, int, int]]) -> None:
    rec = SeqRecord(Seq(seq), id="synth", name="synth", description="synthetic")
    rec.annotations["molecule_type"] = "DNA"
    for gene, s0, e0, strand, *ftype in feats:
        rec.features.append(SeqFeature(
            FeatureLocation(s0, e0, strand=strand), type=ftype[0] if ftype else "CDS",
            qualifiers={"gene": [gene], "transl_table": [str(CODE)]},
        ))
    SeqIO.write(rec, str(path), "genbank")


def main() -> int:
    tmp = Path(tempfile.mkdtemp(prefix="gene_qc_coord_"))

    cox1 = orf(100)    # 303 nt
    nd4l = orf(60)     # 183 nt
    atp6 = orf(80)     # 243 nt  — in the reference only
    cytb = orf(70)     # 213 nt
    nd1  = orf(50)     # 153 nt
    cox3 = orf(90)     # 273 nt — annotated without the stop codon (convention)
    nd2  = orf(60)     # 183 nt — annotated 30 nt downstream, leaving a gap at the tRNA
    nd6  = orf(60)     # 183 nt — in the molecule; the reference has 10 more codons
    nd6_ext = orf(4)[:-3]    # 12 nt only in the reference, ahead of ND6
    nd4  = orf(100)    # 303 nt — annotated 100 nt further, over a real tRNA
    nd5  = orf(110)    # 333 nt — correct, with a spurious tRNA predicted inside
    nd3  = orf(70)     # 213 nt — the same case as ND4, on the − strand
    cox2 = orf(65)     # 198 nt — tRNA overlapping 21 nt of the gene, by alignment
    atp8 = orf(100)    # 303 nt in the reference; only 102 nt in the molecule, with a
                       # spurious tRNA inside the extrapolation — the clamp has to refuse

    # Reference: every gene annotated on its real span.
    ref_seq, ref_feats, pos = "", [], 0
    for gene, s in (("COX1", cox1), ("ND4L", nd4l), ("ATP6", atp6),
                    ("CYTB", cytb), ("ND1", nd1), ("COX3", cox3),
                    ("ND2", nd2), ("ND6", nd6_ext + nd6),
                    ("ND4", nd4), ("ND5", nd5), ("ND3", nd3), ("COX2", cox2),
                    ("ATP8", atp8)):
        ref_seq += spacer(100)
        pos = len(ref_seq)
        ref_seq += s
        ref_feats.append((gene, pos, pos + len(s), 1))
    ref_gb = tmp / "reference.gb"
    genbank(ref_gb, ref_seq, ref_feats)

    # Test molecule. ATP6 is left out entirely; ND1 appears twice, once intact
    # and once as a diverged copy, both annotated; and a second COX1 feature
    # overlaps the first one by 120 nt.
    mol  = spacer(200)
    p_cox1 = len(mol); mol += cox1
    mol += spacer(150)
    p_nd4l = len(mol); mol += nd4l
    mol += spacer(150)
    p_cytb = len(mol); mol += cytb
    mol += spacer(150)
    p_nd1a = len(mol); mol += nd1              # intact copy
    mol += spacer(300)
    nd1_dup = degrade(nd1)
    p_nd1b = len(mol); mol += nd1_dup          # diverged copy (NUMT-like)
    mol += spacer(150)
    p_cox3 = len(mol); mol += cox3
    mol += spacer(150)
    # The two neighbour-evidence cases: a tRNA abutting the real gene.
    p_trnA = len(mol); mol += spacer(70)       # tRNA before ND2
    p_nd2  = len(mol); mol += nd2
    mol += spacer(150)
    p_trnB = len(mol); mol += spacer(70)       # tRNA before ND6
    p_nd6  = len(mol); mol += nd6
    mol += spacer(150)
    # A CDS does not run through a tRNA. ND4 is annotated 100 nt past its real
    # end, swallowing the whole trnH and stopping 30 nt before ND5 — the
    # arrangement of the stingless bee contig. The reference hit stops at the tRNA,
    # so the tRNA is real and the annotation ran over it.
    p_nd4  = len(mol); mol += nd4
    p_trnH = len(mol); mol += spacer(70)
    mol += spacer(30)
    # The opposite case: trnX is a spurious prediction inside ND5, which the
    # reference hit covers whole. It is not a limit, and must not shorten the gene.
    p_nd5  = len(mol); mol += nd5
    mol += spacer(150)
    # The same as ND4, on the − strand: the gene's 3' end is its lowest-coordinate
    # end, and that is where the annotation runs through trnY.
    p_trnY = len(mol); mol += spacer(70)
    p_nd3  = len(mol); mol += str(Seq(nd3).reverse_complement())
    mol += spacer(150)
    # The other direction of the neighbour verdict, which the clamp does not
    # reach: here what runs into the tRNA is **aligned** sequence, not
    # extrapolation. trnC is predicted 21 nt over the real start of COX2, and the
    # annotation starts at the end of the tRNA. The hit covers the whole protein,
    # so there is nothing extrapolated to clamp, and the neighbour corroborates the
    # annotation.
    p_trnC = len(mol); mol += spacer(49)
    p_cox2 = len(mol); mol += cox2
    mol += spacer(150)
    # The limit of the clamp: here only a third of ATP8 is in the molecule,
    # ext_3prime projects ~200 nt, and inside that extrapolation there is a
    # predicted tRNA. Clamping on it would cut half the span — it is a spurious
    # prediction where the gene still has to fit, not a boundary. It is the
    # stingless bee COX1.
    p_atp8 = len(mol); mol += atp8[:102]
    mol += spacer(48)
    p_trnZ = len(mol); mol += spacer(65)
    mol += spacer(200)

    feats = [
        ("COX1", p_cox1,      p_cox1 + len(cox1),      1),   # exact
        ("ND4L", p_nd4l + 3,  p_nd4l + len(nd4l),      1),   # 3 extra nt at the 5' end
        ("CYTB", p_cytb,      p_cytb + len(cytb) - 30, 1),   # truncated 30 nt at the 3' end
        ("ND1",  p_nd1b,      p_nd1b + len(nd1_dup),   1),   # diverged copy
        ("ND1",  p_nd1a,      p_nd1a + len(nd1),       1),   # intact copy
        ("COX1", p_cox1 + 60, p_cox1 + 180,            1),   # overlap > 50 nt
        ("COX3", p_cox3,      p_cox3 + len(cox3) - 3,  1),   # without the stop: convention
        ("trnA", p_trnA,      p_trnA + 70,             1, "tRNA"),
        ("ND2",  p_nd2 + 30,  p_nd2 + len(nd2),        1),   # 30 nt past the tRNA
        ("trnB", p_trnB,      p_trnB + 70,             1, "tRNA"),
        ("ND6",  p_nd6,       p_nd6 + len(nd6),        1),   # correct; it is the span that overruns
        ("ND4",  p_nd4,       p_nd4 + len(nd4) + 100,  1),   # 100 nt over trnH
        ("trnH", p_trnH,      p_trnH + 70,             1, "tRNA"),
        ("ND5",  p_nd5,       p_nd5 + len(nd5),        1),   # correct
        ("trnX", p_nd5 + 90,  p_nd5 + 160,             1, "tRNA"),   # spurious, inside ND5
        ("trnY", p_trnY,      p_trnY + 70,             1, "tRNA"),
        ("ND3",  p_trnY - 30, p_nd3 + len(nd3),       -1),   # − strand, 100 nt over trnY
        ("trnC", p_trnC,      p_cox2 + 21,             1, "tRNA"),  # 21 nt inside COX2
        ("COX2", p_cox2 + 21, p_cox2 + len(cox2),      1),   # starts at the end of trnC
        ("ATP8", p_atp8,      p_atp8 + 102,            1),   # only the first third
        ("trnZ", p_trnZ,      p_trnZ + 65,             1, "tRNA"),  # in the extrapolation
    ]
    mol_gb = tmp / "molecule.gb"
    genbank(mol_gb, mol, feats)

    rec = SeqIO.read(str(mol_gb), "genbank")
    cfg = {"project": {"genetic_code": CODE}, "input": {"reference_gb": str(ref_gb)}}
    df = cds_coordinate_qc(cfg, rec, tmp)

    def row(gene, start1):
        m = df[(df["gene"] == gene) & (df["feature_start"] == start1)]
        return m.iloc[0] if len(m) else None

    fails = []

    def check(label, cond, got):
        print(f"{'OK  ' if cond else 'FAIL'} {label}: {got}")
        if not cond:
            fails.append(label)

    r = row("COX1", p_cox1 + 1)
    check("exact COX1", r is not None and r["status"] == "COORD_EXACT",
          None if r is None else r["status"])

    r = row("ND4L", p_nd4l + 4)
    check("ND4L shifted 3 nt at the 5' end",
          r is not None and r["status"] == "COORD_SHIFT" and r["delta_start_nt"] == -3,
          None if r is None else f"{r['status']} delta_start={r['delta_start_nt']}")

    r = row("CYTB", p_cytb + 1)
    check("CYTB truncated 30 nt at the 3' end",
          r is not None and r["status"] == "COORD_SHIFT" and r["delta_end_nt"] == 30,
          None if r is None else f"{r['status']} delta_end={r['delta_end_nt']}")

    # The pair that separates convention from truncation: CYTB above loses 30 nt at
    # the 3' end and has to report the 30; COX3 loses exactly the stop codon, followed
    # by the stop, and is a complete annotation under the other convention.
    r = row("COX3", p_cox3 + 1)
    check("COX3 annotated without the stop codon is exact",
          r is not None and r["status"] == "COORD_EXACT",
          None if r is None else f"{r['status']} delta_end={r['delta_end_nt']}")

    r = row("ND1", p_nd1b + 1)
    check("ND1 on the diverged copy points to another locus",
          r is not None and r["status"] == "COORD_DIFFERENT_LOCUS" and r["duplicated_gene"] == "yes",
          None if r is None else f"{r['status']} duplicated={r['duplicated_gene']}")

    r = row("ND1", p_nd1a + 1)
    check("ND1 on the intact copy",
          r is not None and r["status"] == "COORD_EXACT" and r["duplicated_gene"] == "yes",
          None if r is None else f"{r['status']} duplicated={r['duplicated_gene']}")

    r = df[df["gene"] == "ATP6"]
    check("ATP6 absent from the annotation",
          len(r) == 1 and r.iloc[0]["status"] == "CDS_ABSENT_FROM_ANNOTATION",
          None if not len(r) else r.iloc[0]["status"])

    # The neighbour boundary arbitrates in both directions. In ND2 the annotation
    # starts 30 nt after the tRNA and the hit abuts it: the neighbour corroborates
    # the hit — the anuran ND1 case. In ND6 it is the reverse: the annotation abuts
    # the tRNA and the span runs 30 nt into it, because the reference protein has
    # 10 more codons at the front. Without both directions the signal would only
    # be a bias in favour of tblastn.
    r = row("ND2", p_nd2 + 31)
    check("the neighbour corroborates the tblastn hit (the annotation leaves a 30 nt gap)",
          r is not None and r["neighbor_support"] == "start:tblastn"
          and r["gap_start_nt"] == 30 and r["tblastn_gap_start_nt"] == 0,
          None if r is None else f"{r['neighbor_support']} "
                                 f"gap_ann={r['gap_start_nt']} gap_hit={r['tblastn_gap_start_nt']}")

    # In the reference ND6 has 10 more codons at the front, and ext_5prime projects
    # those 30 nt into the preceding tRNA. It is extrapolation, not alignment, so it
    # yields to the neighbour boundary: the span is clamped and comes to match the
    # annotation, which was right. It is the anuran ND4L case.
    r = row("ND6", p_nd6 + 1)
    # Clamped, the span matches the annotation: COORD_EXACT and delta 0 at both
    # ends. The hit gaps stay "." because only the COORD_SHIFT branch fills them —
    # there is nothing left to arbitrate.
    check("an extrapolation that would run into the tRNA is clamped at its boundary",
          r is not None and r["rna_clamp_start_nt"] == 12
          and r["status"] == "COORD_EXACT" and r["delta_start_nt"] == 0,
          None if r is None else f"{r['status']} clamp={r['rna_clamp_start_nt']} "
                                 f"delta_start={r['delta_start_nt']}")

    r = row("COX2", p_cox2 + 22)
    check("the neighbour corroborates the annotation when aligned sequence runs in (no clamp)",
          r is not None and r["neighbor_support"] == "start:annotation"
          and r["gap_start_nt"] == 0 and r["tblastn_gap_start_nt"] == -21
          and r["rna_clamp_start_nt"] == 0,
          None if r is None else f"{r['neighbor_support']} "
                                 f"gap_ann={r['gap_start_nt']} gap_hit={r['tblastn_gap_start_nt']} "
                                 f"clamp={r['rna_clamp_start_nt']}")

    # The tRNA rule, in its three situations. Without it ND4 and ND3 get their
    # neighbour measured against the next gene, and not against the tRNA they
    # swallowed: flanking_features only considers a feature that ends after this
    # one, so a tRNA entirely inside the CDS is invisible and the arbitration
    # corroborates the stretched annotation. The negative gap is exactly how much
    # to cut.
    r = row("ND4", p_nd4 + 1)
    check("ND4 runs through trnH and is arbitrated against it",
          r is not None and "tRNA:trnH" in str(r["crosses_rna"])
          and r["neighbor_support"] == "end:tblastn" and r["gap_end_nt"] == -100,
          None if r is None else f"{r['crosses_rna']} {r['neighbor_support']} "
                                 f"gap_ann={r['gap_end_nt']} gap_hit={r['tblastn_gap_end_nt']}")

    r = row("ND3", p_trnY - 29)
    check("ND3 on the − strand runs through trnY and is arbitrated against it",
          r is not None and "tRNA:trnY" in str(r["crosses_rna"])
          and r["neighbor_support"] == "start:tblastn" and r["gap_start_nt"] == -100,
          None if r is None else f"{r['crosses_rna']} {r['neighbor_support']} "
                                 f"gap_ann={r['gap_start_nt']} gap_hit={r['tblastn_gap_start_nt']}")

    r = row("ND5", p_nd5 + 1)
    check("a spurious tRNA inside ND5 is not a limit and does not shorten the gene",
          r is not None and r["status"] == "COORD_EXACT" and r["crosses_rna"] == ".",
          None if r is None else f"{r['status']} crosses_rna={r['crosses_rna']}")

    r = row("ATP8", p_atp8 + 1)
    check("clamp refused when it would cut half the span (spurious RNA)",
          r is not None and r["rna_clamp_end_nt"] == 0,
          None if r is None else f"clamp_end={r['rna_clamp_end_nt']} "
                                 f"delta_end={r['delta_end_nt']}")

    r = row("COX1", p_cox1 + 61)
    check("CDS overlap recorded",
          r is not None and r["overlaps_cds"].startswith("COX1:"),
          None if r is None else r["overlaps_cds"])

    print()
    if fails:
        print("TEST FAILED:", ", ".join(fails))
        return 1
    print("TEST OK")
    return 0


if __name__ == "__main__":
    sys.exit(main())
