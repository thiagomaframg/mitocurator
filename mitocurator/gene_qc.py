from __future__ import annotations
from pathlib import Path
from collections import defaultdict
from Bio.Data import CodonTable
from Bio.Seq import Seq
from Bio.SeqFeature import AfterPosition, BeforePosition
import pandas as pd
from .io import read_record, feature_name, normalize_gene_name
from .refinement import _intergenic_gaps, _load_ref_proteins, _normalize_token
from .utils import (PARTIAL_STOPS, clamp_span_to_rna, coding_nt, ensure_dir, incomplete_stop,
                    safe_get, stop_adjusted_span, tblastn_cds_span)

# Overlap between two CDS beyond this is an annotation collision, not the
# canonical metazoan arrangement: the longest real overlap is ATP8/ATP6, ~43 nt
# in vertebrates and ~7 nt in insects, and ND4L/ND4 share ~7 nt.
CDS_OVERLAP_MAX_NT = 50

# Features that can delimit a gene: a "gene" feature only duplicates the span of
# the CDS or tRNA it names, and "source" covers the whole molecule.
NEIGHBOR_TYPES = {"CDS", "tRNA", "rRNA"}

# Difference, in nt, below which the neighbouring feature says nothing about
# which of two candidate boundaries is right. Metazoan mitogenomes pack their
# genes, but not uniformly: measured over the curated stingless bee molecule and
# three complete anuran references, half of the 100 CDS boundaries sit within
# 1 nt of their neighbour and the rest are either canonical overlaps (ATP8/ATP6
# -10, ND4L/ND4 -7, ND5/ND6 -17) or real spacers (34 to 37 nt before ND5). So no
# absolute distance means "adjacent" -- what the neighbour gives is a comparison,
# with both candidates measured against the same feature. The floor is the same
# 9 nt valley measured for refinement.coord_shift_min_delta_nt: under it the
# difference between the two gaps is reference noise.
NEIGHBOR_SUPPORT_MIN_DIFF_NT = 9

# A CDS that runs this far into an RNA to reach a full stop, with a T/TA stop in
# frame just before the RNA, is flagged. Over 188 such CDS of 147 species annotated
# with MitoFinder, ending at the T/TA gave the RefSeq 3' end in 91 % from 4 nt up;
# at 1-2 nt the RefSeq sided with the full stop about as often (annotation
# convention), so those are left alone. The maximum is the widest overlap measured.
STOP_OVERRUN_MIN_NT = 4
STOP_OVERRUN_MAX_NT = 30

def flanking_features(record, feat):
    """The annotated features immediately before and after feat, in genomic order.

    "Before" is the feature with the latest start among those starting before
    feat, not the latest end: a CDS annotated 14 nt into its upstream tRNA (the
    anuran ND1) must still be measured against that tRNA, and asking for a
    neighbour that ends before feat starts would skip it and reach for whatever
    came earlier. Returns (label, end0, label, start0), each None where there is
    no neighbour on that side -- the wrap of a circular molecule is not followed,
    so the first and last features have one neighbour each.
    """
    s0, e0 = int(feat.location.start), int(feat.location.end)
    cand = [f for f in record.features if f.type in NEIGHBOR_TYPES and f is not feat]
    up = max((f for f in cand if int(f.location.start) < s0),
             key=lambda f: int(f.location.start), default=None)
    dn = min((f for f in cand if int(f.location.end) > e0),
             key=lambda f: int(f.location.start), default=None)
    return (
        f"{up.type}:{feature_name(up)}" if up is not None else None,
        int(up.location.end) if up is not None else None,
        f"{dn.type}:{feature_name(dn)}" if dn is not None else None,
        int(dn.location.start) if dn is not None else None,
    )

def neighbor_support(gap_annotation, gap_tblastn) -> str | None:
    """Which candidate boundary the neighbouring feature corroborates, or None.

    Both gaps are the distance from the same neighbour, negative when the
    boundary runs into it. The one that abuts the neighbour while the other
    leaves a hole -- or overlaps it far beyond the canonical few nt -- is the
    better supported, by at least NEIGHBOR_SUPPORT_MIN_DIFF_NT.
    """
    if gap_annotation is None or gap_tblastn is None:
        return None
    diff = abs(gap_annotation) - abs(gap_tblastn)
    if diff >= NEIGHBOR_SUPPORT_MIN_DIFF_NT:
        return "tblastn"
    if -diff >= NEIGHBOR_SUPPORT_MIN_DIFF_NT:
        return "annotation"
    return None

def crossed_rna_features(record, feat, t_start0, t_end0):
    """RNA features the annotation runs through but the reference placement does not.

    A tRNA or rRNA inside a CDS span is one of two things, and they look alike
    from the CDS alone: a spurious RNA prediction inside a real gene, or a real
    RNA gene the CDS over-ran. The reference protein tells them apart. If the
    tblastn placement also covers the RNA, the two methods agree the gene
    extends past it and the RNA is the spurious one -- in the stingless bee contig
    tRNA-Glu sits inside CYTB and tRNA-Trp inside COX1, neither in the manual
    curation, and treating them as limits would cut CYTB from 1143 to 1073 nt.
    If the placement stops short of the RNA, two independent methods agree the
    gene ends before it: the in-frame stop is not the end of the gene when a
    tRNA is in the way, and the gene terminates at the RNA boundary with a
    truncated stop completed by polyadenylation, which is ordinary in metazoan
    mitogenomes. Resolving the stingless bee CDS as ORFs, this is what keeps ND4
    off tRNA-His (1306 nt instead of 1392) and ND2 off tRNA-Cys (982 instead of
    1044), both at the length of the reference protein.

    Returns the features in genomic order.
    """
    s0, e0 = int(feat.location.start), int(feat.location.end)
    lo, hi = min(t_start0, t_end0), max(t_start0, t_end0)
    crossed = []
    for f in record.features:
        if f.type not in ("tRNA", "rRNA"):
            continue
        a, b = int(f.location.start), int(f.location.end)
        if s0 <= a and b <= e0 and not (lo <= a and b <= hi):
            crossed.append(f)
    return sorted(crossed, key=lambda f: int(f.location.start))

def feature_bounds(feat):
    return int(feat.location.start) + 1, int(feat.location.end)

def strand_symbol(feat):
    return "+" if feat.location.strand == 1 else "-" if feat.location.strand == -1 else "."

def extract_feature_seq(record, feat):
    return feat.extract(record.seq)

def translate_cds(seq, genetic_code: int):
    # Do not trim terminal stop; user needs explicit reporting.
    return str(Seq(str(seq)).translate(table=genetic_code, to_stop=False))

def stop_report(aa: str, nt: str):
    stops = []
    for i, a in enumerate(aa, start=1):
        if a == "*":
            status = "terminal" if i == len(aa) else "internal"
            codon = nt[(i-1)*3:i*3]
            stops.append((i, codon, status))
    internal = [s for s in stops if s[2] == "internal"]
    terminal = any(s[2] == "terminal" for s in stops)
    return stops, internal, terminal

def open_ends(feat) -> tuple[bool, bool]:
    """Whether the annotation declares the feature partial (< or >) at its 5' and 3' end."""
    first, last = feat.location.parts[0], feat.location.parts[-1]
    five = first.end if first.strand == -1 else first.start
    three = last.start if last.strand == -1 else last.end
    fuzzy = (BeforePosition, AfterPosition)
    return isinstance(five, fuzzy), isinstance(three, fuzzy)

def stop_overrun(record, feat, nt: str) -> tuple[int, str, object] | None:
    """(k, stop, rna) for a CDS whose last k nt lie on a same-strand RNA with a T or
    TA stop in frame just before it. The smallest such k decides: below
    STOP_OVERRUN_MIN_NT nothing is returned.
    """
    if len(feat.location.parts) != 1:
        return None
    s0, e0, strand = int(feat.location.start), int(feat.location.end), feat.location.strand
    overlapping = []
    for f in record.features:
        if f.type not in ("tRNA", "rRNA") or len(f.location.parts) != 1 or f.location.strand != strand:
            continue
        a, b = int(f.location.start), int(f.location.end)
        k, reaches_end = (b - s0, a <= s0) if strand == -1 else (e0 - a, b >= e0)
        if reaches_end and 0 < k <= STOP_OVERRUN_MAX_NT and k < len(nt):
            overlapping.append((k, f))
    for k, f in sorted(overlapping, key=lambda x: x[0]):
        cut = len(nt) - k
        stop = nt[cut - cut % 3:cut]
        if stop in PARTIAL_STOPS:
            return (k, stop, f) if k >= STOP_OVERRUN_MIN_NT else None
    return None

def boundary_findings(record, feat, nt: str, terminal_stop: str, genetic_code: int) -> list[tuple[str, str]]:
    """(decision_hint, comment) for each end of a CDS that asks for a look.

    None of this shows in the translation checks: a CDS cut at a codon edge, or
    read on into the next RNA, is a multiple of three with no internal stop, and
    the first codon is read like any other. A truncated stop (T/TA) counts as a
    stop; an end declared partial is not judged. Reported only: nothing is moved.
    """
    open5, open3 = open_ends(feat)
    found = []
    if terminal_stop == "no" and not open3:
        found.append(("CHECK_TERMINAL_STOP", "no stop codon at the 3' end"))
    starts = CodonTable.unambiguous_dna_by_id[genetic_code].start_codons
    if nt[:3] not in starts and not open5:
        found.append(("CHECK_START_CODON",
                      f"{nt[:3]} is not a start codon of genetic code {genetic_code}"))
    if terminal_stop == "yes" and len(nt) % 3 == 0 and not open3:
        over = stop_overrun(record, feat, nt)
        if over:
            k, stop, rna = over
            end = int(feat.location.start) + k + 1 if feat.location.strand == -1 else int(feat.location.end) - k
            found.append(("CHECK_STOP_OVERRUN",
                          f"runs {k} nt into {rna.type}:{feature_name(rna)} to a full stop; "
                          f"ending at position {end} would leave a {stop} stop"))
    return found

def summarize_features(record, genetic_code: int):
    rows = []
    for feat in record.features:
        if feat.type == "source":
            continue
        start, end = feature_bounds(feat)
        name = feature_name(feat)
        product = feat.qualifiers.get("product", ["."])[0]
        gene = feat.qualifiers.get("gene", [name])[0]
        norm = normalize_gene_name(gene if gene != "." else product)
        seq = extract_feature_seq(record, feat)
        length_nt = len(seq)
        row = {
            "seqid": record.id,
            "feature_type": feat.type,
            "gene": gene,
            "gene_normalized": norm,
            "product": product,
            "start": start,
            "end": end,
            "strand": strand_symbol(feat),
            "length_nt": length_nt,
            "length_aa": ".",
            "multiple_of_three": ".",
            "internal_stop_count": ".",
            "internal_stop_positions": ".",
            "terminal_stop": ".",
            "status": "OK",
            "decision_hint": "OK",
            "comment": ".",
        }
        if feat.type == "CDS":
            nt = coding_nt(feat, record.seq)
            aa = translate_cds(nt, genetic_code)
            stops, internal, terminal = stop_report(aa, nt)
            row["length_aa"] = len(aa)
            row["multiple_of_three"] = "yes" if len(nt) % 3 == 0 else "no"
            row["internal_stop_count"] = len(internal)
            row["internal_stop_positions"] = ",".join([str(s[0]) for s in internal]) if internal else "."
            # Truncated stop completed by polyadenylation: the length is not a
            # multiple of 3 by construction, and that is not a problem. See incomplete_stop.
            partial = None if terminal else incomplete_stop(record, feat, genetic_code)
            row["terminal_stop"] = "yes" if terminal else f"incomplete ({partial})" if partial else "no"
            if len(nt) % 3 != 0 and internal:
                row["status"] = "PROBLEM"
                row["decision_hint"] = "CHECK_FRAMESHIFT_AND_INTERNAL_STOP"
            elif len(nt) % 3 != 0 and not partial:
                row["status"] = "PROBLEM"
                row["decision_hint"] = "CHECK_LENGTH_NOT_MULTIPLE_OF_THREE"
            elif internal:
                row["status"] = "PROBLEM"
                row["decision_hint"] = "CHECK_INTERNAL_STOP"
            found = boundary_findings(record, feat, nt, row["terminal_stop"], genetic_code)
            if found:
                row["comment"] = "; ".join(comment for _, comment in found)
                if row["status"] == "OK":
                    row["status"], row["decision_hint"] = "PROBLEM", found[0][0]
        elif feat.type == "tRNA":
            if length_nt < 50 or length_nt > 200:
                row["status"] = "TRNA_LENGTH_ARTIFACT"
                row["decision_hint"] = "TRNA_LENGTH_ARTIFACT"
                row["comment"] = (
                    f"tRNA length {length_nt} nt outside expected 60-90 nt range; "
                    "likely circular wrap artifact"
                )
        rows.append(row)
    return pd.DataFrame(rows)

def cds_coordinate_qc(config: dict, record, outdir: Path) -> pd.DataFrame:
    """Coordinate check for every CDS by tblastn, independent of the annotator.

    summarize_features only ever sees the translation. A CDS the annotator
    shifted by a few nt without creating an internal stop passes every check
    and leaves the pipeline wrong — the annotator's blind spot. The reference
    protein placed back on the molecule by tblastn is an independent statement
    of where the gene is, so the annotated boundaries can be compared to it.

    Reported per CDS: the boundary deltas against the tblastn hit, whether the
    hit lands on a locus that does not overlap the annotation at all (which is
    what happens on a partly duplicated assembly), genes of the reference with
    no CDS in the record, the same gene annotated more than once, and CDS pairs
    overlapping beyond the canonical arrangement.

    Deltas are genomic, not gene-oriented: delta_start_nt = tblastn start minus
    annotated start, so a positive value means the hit begins further along the
    molecule regardless of strand. That is the number to apply to a GenBank
    location.

    Where the two disagree, the flanking features arbitrate. The reference hit
    and the annotation are two candidate boundaries for the same gene, and the
    neighbouring tRNA or rRNA was annotated by a different method than the CDS --
    MiTFi, not MitoFinder -- so it is independent evidence of where this gene has
    to stop. The gap from that same neighbour is reported for both candidates and
    neighbor_support names the one it corroborates. In the anuran ND1 this is the
    whole diagnosis: the hit abuts tRNA-Leu2 in 10 of 10 samples while the
    annotation leaves a 22 to 61 nt hole or eats 14 nt of the tRNA.

    An RNA the CDS swallowed whole takes precedence as that neighbour -- see
    crossed_rna_features for why the reference hit is what tells a real RNA
    boundary from a spurious prediction inside the gene.
    """
    genetic_code = int(config["project"]["genetic_code"])
    ref_gb       = safe_get(config, ["input", "reference_gb"], None)
    evalue       = float(safe_get(config, ["gene_qc", "tblastn_evalue"], 1e-5))

    if not ref_gb:
        return pd.DataFrame()
    ref_proteins = _load_ref_proteins(Path(ref_gb), genetic_code)
    if not ref_proteins:
        return pd.DataFrame()

    # Query, subject and raw BLAST output kept as evidence, out of the way.
    ev_dir = ensure_dir(outdir / "tblastn")
    genome_fa = ev_dir / "qc_genome.fa"
    genome_fa.write_text(f">{record.id}\n{str(record.seq).upper()}\n")

    cds_feats: list[tuple[str, object]] = []
    for feat in record.features:
        if feat.type != "CDS":
            continue
        raw = (feat.qualifiers.get("gene") or feat.qualifiers.get("product") or [feature_name(feat)])[0]
        cds_feats.append((_normalize_token(raw), feat))

    n_feats_per_gene: dict[str, int] = defaultdict(int)
    for gene, _ in cds_feats:
        n_feats_per_gene[gene] += 1

    # CDS pairs sharing more sequence than the canonical arrangement allows.
    overlaps: dict[int, list[str]] = defaultdict(list)
    for i in range(len(cds_feats)):
        for j in range(i + 1, len(cds_feats)):
            a, b = cds_feats[i][1], cds_feats[j][1]
            shared = min(int(a.location.end), int(b.location.end)) - max(int(a.location.start), int(b.location.start))
            if shared > CDS_OVERLAP_MAX_NT:
                overlaps[i].append(f"{cds_feats[j][0]}:{shared}")
                overlaps[j].append(f"{cds_feats[i][0]}:{shared}")

    coords_cache: dict[str, tuple[int, int, int] | None] = {}
    rows = []

    for idx, (gene, feat) in enumerate(cds_feats):
        f_start0, f_end0 = int(feat.location.start), int(feat.location.end)
        f_strand = feat.location.strand or 1
        row = {
            "seqid": record.id,
            "gene": gene,
            "status": "COORD_NO_REFERENCE",
            "feature_start": f_start0 + 1,
            "feature_end": f_end0,
            "feature_strand": "+" if f_strand == 1 else "-",
            "feature_length_nt": f_end0 - f_start0,
            "tblastn_start": ".",
            "tblastn_end": ".",
            "tblastn_strand": ".",
            "tblastn_length_nt": ".",
            "delta_start_nt": ".",
            "delta_end_nt": ".",
            "delta_length_nt": ".",
            "duplicated_gene": "yes" if n_feats_per_gene[gene] > 1 else "no",
            "overlaps_cds": ",".join(overlaps[idx]) if overlaps[idx] else ".",
            "upstream_feature": ".",
            "gap_start_nt": ".",
            "tblastn_gap_start_nt": ".",
            "downstream_feature": ".",
            "gap_end_nt": ".",
            "tblastn_gap_end_nt": ".",
            "neighbor_support": ".",
            "crosses_rna": ".",
            "rna_clamp_start_nt": ".",
            "rna_clamp_end_nt": ".",
            "comment": ".",
        }

        # Structural context, independent of the reference: reported for every
        # CDS, including the ones with no protein in the reference GenBank.
        up_label, up_end0, dn_label, dn_start0 = flanking_features(record, feat)
        row["upstream_feature"]   = up_label or "."
        row["downstream_feature"] = dn_label or "."
        if up_end0 is not None:
            row["gap_start_nt"] = f_start0 - up_end0
        if dn_start0 is not None:
            row["gap_end_nt"] = dn_start0 - f_end0

        if gene not in ref_proteins:
            row["comment"] = "gene has no protein in the reference GenBank"
            rows.append(row)
            continue

        if gene not in coords_cache:
            tsv  = ev_dir / f"{gene}_tblastn.tsv"
            span = tblastn_cds_span(
                ref_proteins[gene], genome_fa, genetic_code, tsv, evalue,
            )
            # The extrapolated part of the span yields to the boundary of the
            # neighbouring tRNA/rRNA, so that both candidates are compared on equal
            # terms: without this the span takes credit for nt the neighbour
            # contradicts, and the reported shift belongs to the extrapolation, not
            # to the annotation.
            coords_cache[gene] = (
                (None, 0, 0) if span is None
                else (lambda t: (t[:3], t[3], t[4]))(
                    clamp_span_to_rna(span, tsv, record))
            )

        coords, clamp_lo, clamp_hi = coords_cache[gene]
        row["rna_clamp_start_nt"] = clamp_lo
        row["rna_clamp_end_nt"]   = clamp_hi
        if coords is None:
            row["status"]  = "COORD_NO_TBLASTN_HIT"
            row["comment"] = "reference protein does not hit the molecule; reference may be too divergent"
            rows.append(row)
            continue

        # The cache holds the protein span; the terminal stop codon is added only
        # when this feature is annotated with one (see stop_adjusted_span).
        t_start0, t_end0, t_strand = stop_adjusted_span(
            coords, feat, record, genetic_code
        )
        t_start0 = max(0, t_start0)
        t_end0   = min(len(record.seq), t_end0)
        row["tblastn_start"]     = t_start0 + 1
        row["tblastn_end"]       = t_end0
        row["tblastn_strand"]    = "+" if t_strand == 1 else "-"
        row["tblastn_length_nt"] = t_end0 - t_start0
        row["delta_start_nt"]    = t_start0 - f_start0
        row["delta_end_nt"]      = t_end0 - f_end0
        row["delta_length_nt"]   = (t_end0 - t_start0) - (f_end0 - f_start0)

        # An RNA the annotation runs through and the reference placement does not
        # is this gene's boundary, and it has to replace the neighbour the
        # genomic scan picked. flanking_features asks for a feature that ends
        # after this one, so an RNA the CDS swallowed whole is invisible to it
        # and the gap gets measured against whatever lies beyond -- which makes
        # the arbitration back the over-extended annotation. In the stingless bee
        # contig an ND4 running over tRNA-His leaves 5 nt to ND5 while the
        # reference hit leaves 91, so neighbor_support returns "annotation" on
        # the one gene whose real end is the tRNA it swallowed.
        crossed = crossed_rna_features(record, feat, t_start0, t_end0)
        if crossed:
            row["crosses_rna"] = ",".join(
                f"{f.type}:{feature_name(f)}:{int(f.location.start) + 1}..{int(f.location.end)}"
                for f in crossed
            )
            after  = [f for f in crossed if int(f.location.start) >= t_end0]
            before = [f for f in crossed if int(f.location.end)   <= t_start0]
            if after:
                limit = min(after, key=lambda f: int(f.location.start))
                dn_start0 = int(limit.location.start)
                row["downstream_feature"] = f"{limit.type}:{feature_name(limit)}"
                row["gap_end_nt"] = dn_start0 - f_end0
            if before:
                limit = max(before, key=lambda f: int(f.location.end))
                up_end0 = int(limit.location.end)
                row["upstream_feature"] = f"{limit.type}:{feature_name(limit)}"
                row["gap_start_nt"] = f_start0 - up_end0

        if min(f_end0, t_end0) - max(f_start0, t_start0) <= 0:
            row["status"]  = "COORD_DIFFERENT_LOCUS"
            row["comment"] = ("tblastn places this gene on a span that does not overlap the "
                              "annotation at all — check for a duplicated or rearranged region")
        elif row["delta_start_nt"] == 0 and row["delta_end_nt"] == 0:
            row["status"] = "COORD_EXACT"
        else:
            row["status"] = "COORD_SHIFT"
            # Only a shift poses the question. A hit on another locus makes the
            # flanking features of this one irrelevant, and an exact match has
            # nothing to arbitrate.
            verdicts = []
            for side, gap_ann, gap_blast in (
                ("start", f_start0 - up_end0 if up_end0 is not None else None,
                          t_start0 - up_end0 if up_end0 is not None else None),
                ("end",   dn_start0 - f_end0 if dn_start0 is not None else None,
                          dn_start0 - t_end0 if dn_start0 is not None else None),
            ):
                if gap_blast is not None:
                    row[f"tblastn_gap_{side}_nt"] = gap_blast
                v = neighbor_support(gap_ann, gap_blast)
                if v is not None:
                    verdicts.append(f"{side}:{v}")
            row["neighbor_support"] = ",".join(verdicts) if verdicts else "."
        if t_strand != f_strand:
            row["comment"] = ("strand disagrees with the tblastn hit"
                              if row["comment"] == "." else row["comment"] + "; strand disagrees")
        if f_start0 == 0 or f_end0 == len(record.seq):
            # A gene split by the rotation point is annotated as the fragment that
            # fits, and tblastn can only hit that fragment: both agree on a span
            # that is not the whole gene. The stingless bee ND6 in the curated molecule
            # is exactly this — 378 nt at position 1, against 522 nt of real gene.
            note = "CDS touches the molecule boundary; may be truncated by the rotation point"
            row["comment"] = note if row["comment"] == "." else row["comment"] + "; " + note
        rows.append(row)

    annotated = {gene for gene, _ in cds_feats}
    for gene in sorted(set(ref_proteins) - annotated):
        rows.append({
            "seqid": record.id, "gene": gene, "status": "CDS_ABSENT_FROM_ANNOTATION",
            "feature_start": ".", "feature_end": ".", "feature_strand": ".",
            "feature_length_nt": ".", "tblastn_start": ".", "tblastn_end": ".",
            "tblastn_strand": ".", "tblastn_length_nt": ".", "delta_start_nt": ".",
            "delta_end_nt": ".", "delta_length_nt": ".", "duplicated_gene": "no",
            "overlaps_cds": ".", "upstream_feature": ".", "gap_start_nt": ".",
            "tblastn_gap_start_nt": ".", "downstream_feature": ".",
            "gap_end_nt": ".", "tblastn_gap_end_nt": ".", "neighbor_support": ".",
            "crosses_rna": ".",
            "rna_clamp_start_nt": ".", "rna_clamp_end_nt": ".",
            "comment": "gene present in the reference but with no CDS in this molecule",
        })

    df = pd.DataFrame(rows)
    # Genomic order, with the genes that have no feature at the end.
    df["_sort"] = pd.to_numeric(df["feature_start"], errors="coerce")
    return df.sort_values("_sort", na_position="last").drop(columns="_sort").reset_index(drop=True)


def intergenic_regions(record, circular: bool = True):
    """Stretches no feature covers. Overlapping and nested features are merged
    first; a join() counts by its parts; a gap across the origin of a circular
    molecule has start > end."""
    n = len(record.seq)

    def neighbour(pos, at_start):
        for f in record.features:
            if f.type != "source" and any(
                    int(p.start if at_start else p.end) == pos for p in f.location.parts):
                return f"{f.type}:{feature_name(f)}"
        return "."

    rows = []
    for gap in _intergenic_gaps(record, circular):
        rows.append({
            "start": gap["start0"] + 1,
            "end": gap["end0"],
            "length": gap["length"],
            "AT_percent": gap["at_content"],
            "upstream_feature": neighbour(gap["start0"], False),
            "downstream_feature": neighbour(gap["end0"] % n, True),
        })
    return pd.DataFrame(rows, columns=["start", "end", "length", "AT_percent",
                                       "upstream_feature", "downstream_feature"])


def diagnose(config: dict, outdir: Path):
    ensure_dir(outdir)
    genetic_code = int(config["project"]["genetic_code"])
    mitogenome = config["input"]["mitogenome"]
    rec, fmt = read_record(mitogenome)

    if not any(f.type != "source" for f in rec.features):
        raise ValueError(f"{mitogenome} has no annotated feature; diagnose needs an "
                         "annotated GenBank (did the annotation step fail?)")
    feature_df = summarize_features(rec, genetic_code)
    topology = str(safe_get(config, ["project", "topology"], "circular"))
    intergenic_df = intergenic_regions(rec, topology == "circular")
    coord_df = cds_coordinate_qc(config, rec, outdir)

    feature_df.to_csv(outdir / "gene_qc.tsv", sep="\t", index=False)
    intergenic_df.to_csv(outdir / "intergenic_regions.tsv", sep="\t", index=False)
    if not coord_df.empty:
        coord_df.to_csv(outdir / "cds_coordinate_qc.tsv", sep="\t", index=False)

    problems = feature_df[feature_df["status"] != "OK"].copy()
    problems.to_csv(outdir / "problematic_features.tsv", sep="\t", index=False)

    # Simple summary markdown
    counts = feature_df["feature_type"].value_counts().to_dict() if not feature_df.empty else {}
    with open(outdir / "diagnostic_summary.md", "w", encoding="utf-8") as f:
        f.write("# MitoCurator diagnostic summary\n\n")
        f.write(f"- Input: `{mitogenome}`\n")
        f.write(f"- Input format: `{fmt}`\n")
        f.write(f"- Sequence ID: `{rec.id}`\n")
        f.write(f"- Length: `{len(rec.seq)}` bp\n")
        f.write(f"- Genetic code: `{genetic_code}`\n\n")
        f.write("## Feature counts\n\n")
        for k, v in sorted(counts.items()):
            f.write(f"- {k}: {v}\n")
        f.write("\n## Problematic features\n\n")
        if problems.empty:
            f.write("No problematic CDS detected by the current rules.\n")
        else:
            f.write(f"{len(problems)} problematic feature(s) detected. See `problematic_features.tsv`.\n")
        f.write("\n## CDS coordinates vs. reference (tblastn)\n\n")
        if coord_df.empty:
            f.write("Not run: no `input.reference_gb` configured, or it has no CDS.\n")
        else:
            absent  = coord_df["status"] == "CDS_ABSENT_FROM_ANNOTATION"
            flagged = coord_df[coord_df["status"] != "COORD_EXACT"]
            f.write(f"- CDS features checked: {(~absent).sum()}\n")
            f.write(f"- Boundaries matching the reference hit exactly: "
                    f"{(coord_df['status'] == 'COORD_EXACT').sum()}\n")
            f.write(f"- Reference genes with no CDS in this molecule: {absent.sum()}\n")
            if flagged.empty:
                f.write("\nEvery CDS matches the reference hit exactly.\n")
            else:
                flagged = flagged.assign(
                    _mag=pd.to_numeric(flagged["delta_length_nt"], errors="coerce").abs()
                ).sort_values("_mag", ascending=False, na_position="first").drop(columns="_mag")
                f.write(f"\n{len(flagged)} CDS flagged — see `cds_coordinate_qc.tsv`:\n\n")
                f.write("| gene | status | Δstart | Δend | Δlength | overlaps | neighbour |\n")
                f.write("|------|--------|-------:|-----:|--------:|----------|-----------|\n")
                for _, r in flagged.iterrows():
                    f.write(f"| {r['gene']} | {r['status']} | {r['delta_start_nt']} | "
                            f"{r['delta_end_nt']} | {r['delta_length_nt']} | {r['overlaps_cds']} | "
                            f"{r['neighbor_support']} |\n")
                f.write("\nΔ are genomic: tblastn hit minus annotation, in nt. The neighbour column\n"
                        "names the candidate boundary the flanking feature corroborates; the gaps it\n"
                        "is read from are in `cds_coordinate_qc.tsv`.\n")
                corrob = flagged["neighbor_support"].astype(str).str.contains("tblastn").sum()
                if corrob:
                    f.write(f"\nIn {corrob} of them the flanking feature corroborates the reference hit\n"
                            "against the annotation.\n")
                crossing = flagged["crosses_rna"].astype(str).ne(".").sum()
                if crossing:
                    f.write(f"\n{crossing} of them run through a tRNA or rRNA that the reference hit\n"
                            "stops short of: the in-frame stop is not the end of the gene when a tRNA\n"
                            "is in the way. See `crosses_rna` in `cds_coordinate_qc.tsv`.\n")
        if not intergenic_df.empty:
            top = intergenic_df.sort_values("length", ascending=False).iloc[0]
            f.write("\n## Largest intergenic region\n\n")
            f.write(f"- Coordinates: {top['start']}..{top['end']}\n")
            f.write(f"- Length: {top['length']} bp\n")
            f.write(f"- A+T: {top['AT_percent']}%\n")
            f.write(f"- Between: {top['upstream_feature']} and {top['downstream_feature']}\n")
    return outdir
