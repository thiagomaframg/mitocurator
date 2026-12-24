"""Local consensus repair for CDS with internal stops or missing from annotation.

Flow per CDS:
  [0] tblastn of reference protein vs assembly → correct CDS coordinates
  [1] extract assembly region ± flank_bp → region.fa
  [2] minimap2 | samtools sort/filter/index → mapped.filtered.bam
  [3] extract mapped reads → reads_candidate.fa
  [4] tblastn reference protein vs reads_candidate.fa → hits_vs_reads.tsv
  [5] extract aligned region from each read with hit (coding orientation), plus
      READ_MARGIN_CODONS on each side
  [6] filter extracted regions: translate 3 frames, keep ≤ max_stops_in_read
      (margins not counted)
  [7] MAFFT filtered regions onto the region in coding orientation (anchor)
      → majority-vote consensus
  [8] boundary shift scan (±shift_nt, 3 frames), then on to the first stop of the
      consensus within READ_MARGIN_CODONS → final candidate (revised at [9] by
      _place_candidate: a stop wholly under an RNA, an end past the origin)
  [8b] if [0] found nothing: blastn candidate vs assembly → coordinates
  [9] validate; audit log JSONL + candidate FASTA (suggest) or in-place edit (apply)

After the repairs, over every CDS: the 3' end against the reads
(_terminal_stop_check), then the truncated stop of a CDS still without a stop
codon (_truncated_stop_check, annotation only).
"""
from __future__ import annotations

import copy
import hashlib
import json
import os
import random
import re
import shutil
import subprocess
import uuid
from collections import Counter
from datetime import datetime
from pathlib import Path

import pysam
from Bio import Align, SeqIO
from Bio.Data import CodonTable
from Bio.Seq import Seq
from Bio.SeqFeature import (AfterPosition, BeforePosition, CompoundLocation,
                            FeatureLocation, SeqFeature)

from . import two_base_sites
from .io import feature_name
from .refinement import _normalize_token
from .utils import (ANCHOR_MIN_COV, ANCHOR_TBLASTN_EVALUE, _best_tblastn_coords,
                    _is_stop, _run_tblastn, best_hit_coverage, cds_table, coding_nt,
                    PARTIAL_STOPS, run_pipeline, safe_get, tool)

_MINIMAP2_PRESETS: dict[str, str] = {
    "hifi":     "-ax map-hifi",
    "ont":      "-ax map-ont",
    "clr":      "-ax map-pb",
    "illumina": "-ax sr",
}

# Floors for the blastn hit used to anchor the splice (step [8b]). Candidate and
# assembly come from the same sample, so a real hit is long and near-identical
# even where the assembly is degraded. Measured on stingless bee: the real ND3
# locus gives 87.2% identity over 100% of the candidate, while the AT-rich noise
# hits of a candidate that is genuinely absent from the assembly (ND2) stay at
# 66-70% identity over at most a third of it.
BLASTN_ANCHOR_MIN_QCOV   = 0.5
BLASTN_ANCHOR_MIN_PIDENT = 80.0

# Length budget of the splice. Step [9] excises [start0, end0) and inserts the
# candidate in its place, so a candidate longer than the span **duplicates** coding
# sequence. The
# inserted/excised ratio is recorded in every entry and compared with this limit.
#
# One-sided on purpose: a candidate shorter than the span only deletes, which is a
# different concern with a different cause (the stingless bee ND1 comes out at
# 0.95). Measured both ways on the stingless bee contig, with the bug reproduced end
# to end: the 12 applied entries of the correct run fall between 0.95 and 1.02, and
# the COX1 of the short-anchor run gives 2.08 (inserts 1560 nt over a span of 750).
# The limit sits between the two, with 8 points of margin on one side and 98 on the
# other.
#
# It is a flag, not a refusal: the entry stays APPLIED and the audit log records the
# excess, for the curator to decide. Refusing
# automatically would take from the curator a decision that is theirs, against the
# project's three-level operation, and the limit was measured in a single taxon.
LENGTH_BUDGET_MAX_RATIO = 1.10

# Minimum fraction of the reachable coverage that the pident cutoff may leave
# standing. The density valley was calibrated on HiFi, where a read's HSP covers the
# whole gene and 100% identity would mean the read IS the reference — something that
# does not happen between species. With 150 nt reads the median HSP is ~45 aa, and a
# 45 aa stretch of conserved protein matches the reference 100% by chance: in the
# amphibian COX1 there is a peak of 115 reads at exactly 100%, above the real mode at
# 89-97%. The valley scan runs from the top down, takes that peak for the
# mitochondrial population and discards 1042 of the 1079 reads.
#
# What separates a true valley from a short-match peak is **how much of the
# reachable coverage the cutoff throws away** — the ratio between the protein
# coverage of the union of HSPs above the cutoff and the same coverage with no cutoff
# at all. The ratio is blind to divergence from the reference, which affects
# numerator and denominator alike: the stingless bee ND4L covers only 78.9% of the
# reference because its first 19 aa do not match the assembly, and still gives a
# ratio of 1.000.
#
# Measured on both sets, at the cutoff the valley chose in each gene:
#
#   legitimate valley (stingless bee, HiFi, 11 genes)  0.966  0.966  0.988  1.000 x8
#   spurious valley   (amphibian sample, PE150, 2 genes)  0.558  0.708
#
# The floor sits in the middle of the 0.258 gap. A refused valley does not fall back
# directly: the scan goes on to lower valleys, because below a spurious peak there
# may be the true NUMT valley.
PIDENT_MIN_COVERAGE_FRAC = 0.85

# The read identity floor follows the reference's distance from this genome. A
# fixed floor assumes a close reference: with G. jameensis against H. imbricata
# the truth's own ND1-ND6 are 48-59% identical to the reference, its reads 58-62%
# (best HSP, median), the assembly 58-62%, and a 75% floor kept 0-10 reads per
# gene, so none got a consensus. Mitochondrial reads sit near the assembly's
# identity to the reference, so the floor is that identity minus
# READ_PIDENT_BELOW_ANCHOR_PP, never above min_read_pident. At 50% the 16 ND1-ND6,
# COX2 and CYTB candidates of a control (HiFi and ONT) came out exactly in the
# truth but one, left without a consensus.
READ_PIDENT_BELOW_ANCHOR_PP = 10.0

# The same for the candidate's identity gate (min_identity_pct), with a wider
# margin because the two are not the same measure: the gate counts matches over
# the whole reference (global), the anchor is one local HSP. In G. jameensis the
# truth's global identity sits 0.4-13.4 points below the anchor's (ND6 13.4: its
# HSP covers 52 aa), and a fixed 70% refused every ND1-ND6 and COX2 candidate
# once the reads got through.
IDENTITY_BELOW_ANCHOR_PP = 15.0

# Largest share of the excised span that may lie on another gene's annotated CDS.
# A gene absent from the assembly has nowhere for the reference protein to land but
# a paralog: tblastn of ND4 covers ND5 well enough to confirm the anchor, and the
# splice then writes the recovered ND4 over ND5. Measured on the E1 benchmark
# (200 cases, 2026-11-18), as the share of the span on the largest other CDS:
#
#   anchor on a paralog (10 GENE_ABSENT, ND4->ND5, ND4->ND2, ND5->ND4+ND6)  0.56-1.00
#   every other repair applied (635)                                       <= 0.06
#
# The limit sits in the gap. Unlike the length budget this is a refusal: the splice
# would delete a gene that is there, not lengthen one, and the recovered gene still
# needs an insertion point that this module does not establish (stingless bee ND2).
OTHER_CDS_MAX_FRACTION = 0.5

# The reads are cut this many codons wider than the reference protein on each side
# (_extract_hit_regions), and a candidate without a stop runs on to the first one
# the consensus has within the same distance (_extend_to_stop). Cut at the
# reference's own length, a gene longer than the reference could not come out whole:
# stingless bee COX1 came out at 520 codons, the 521st (TAT, then TAA) being in 41 of
# 41 selected reads, and ND4L lacked its ATA start (75 of 77 reads), M. scutellaris
# ND4L having one codon less inside the gene. Replayed on its 12 genes,
# margins of 3, 5 and 10 give the same lengths, those of the organelle assembly.
READ_MARGIN_CODONS = 5

# Word of the walk that crosses a run of Ns with short reads, and the shortest run it
# is tried on: see _fill_n_runs. The run is one minimap2 -ax sr word (21); shorter ones
# are spanned by the reads that map around them.
FILL_KMER = 31
FILL_MIN_RUN = 21

# A candidate end whose first or last 20 nt are not in the molecule is placed by
# aligning its END_ALIGN_NT nt (_candidate_footprint), each end on its own; an end
# that cannot be placed stays on the anchor span. Falling back to the anchor loses
# the difference: on the HiFi/ONT grid (2026-11-23), ND5 of G. vulgaris with a 1 nt
# deletion in its first codons deleted 8 nt of ND6, and ATP8 of V. berus with one N
# 19 nt from its end deleted 1 nt of ATP6. On a divergent assembly both ends differ,
# and a candidate that carries its stop (_extend_to_stop) reaches past the anchor,
# so the anchor would leave the assembly's stop beside it. Stingless bee contig
# (74-94% scaffold identity): the 22 ends that are the gene's align with 1-6 edits
# and the next placement at least 7 edits worse; the two that are not in the
# contig (5′ of ND1 and of COX1) give 10 and 14 edits and no margin. The edit limit
# sits between; one taxon.
END_ALIGN_NT = 40
END_ALIGN_MAX_EDITS = 8
END_ALIGN_MIN_MARGIN = 3

# The 3' end of each CDS, checked against the reads (_terminal_stop_check). A base
# lost from the stop codon leaves the gene with no internal stop and an incomplete
# stop that looks like the real thing — T or TA completed by polyadenylation — so
# nothing upstream flags it, and the consensus cannot restore it: its fragments end
# at the last codon of the tblastn hit. On the E1 benchmark 93 of 137 such defects
# went undetected and none was restored. What tells a real incomplete stop from a
# lost base is the reads: they carry the same T or TA, or the full codon.
# The window reaches back far enough to hold the stop when the annotator ran the
# gene on to the next in-frame stop (up to 15 nt past the true end on E1). The reads
# vote for the CDS their sequence gives (_terminal_vote), and the correction is the
# reads' own sequence over the window, taken only when it ends the gene in a
# complete stop and leaves every base after that stop as it was.
TERMINAL_WINDOW_IN_NT  = 30
TERMINAL_WINDOW_OUT_NT = 12
TERMINAL_MAX_DELTA_NT  = 3

# The RNA features of the molecule under repair come from MiTFi (or ARWEN /
# tRNAscan), not from the CDS annotator, so where a repaired gene lands relative
# to them is independent evidence — and the splice rewrites whatever sequence it
# covers, tRNA included. Recorded for every repair; never a hard limit, because
# these predictions are wrong often enough to matter: see _rna_context.
_RNA_TYPES = frozenset({"tRNA", "rRNA"})

# local_consensus.consensus_candidate. "off" is the reads-only repair. "rescue" tries a
# second candidate, from the racon consensus of the whole molecule, for every problem
# the reads left without one. "rescue_detect" also takes the annotated CDS the
# consensus disagrees with, which nothing else flagged. See _racon_consensus.
_CONSENSUS_MODES = ("off", "rescue", "rescue_detect")

# Ties each audit entry and summary row to the run that wrote it (the log is
# appended to across runs).
_RUN_ID = ""
_SUMMARY_COLUMNS = ["gene", "problem", "action", "stops_before", "stops_after",
                    "n_fraction", "length_nt", "candidate_id", "run_id"]

# What a first attempt that built a candidate ends in: no second attempt follows.
_CANDIDATE_BUILT = frozenset({"SUGGEST", "APPLIED", "NOT_SELECTED", "NOT_APPROVED",
                              "DIAGNOSE_ONLY", "REJECTED_BREAKS_NEIGHBOUR"})

# The racon stretch of a gene goes in as this many identical reads: the MAFFT
# consensus needs min_depth (5) reads per column, and every later step reads it as
# the reads of the gene.
_RACON_PSEUDO_READS = 10
_RACON_SEGMENT_KMER = 25

# The reads check of a racon candidate (_read_support). Differences from the stretch
# it replaces that are within _SITE_GAP_NT are one site, compared with _SITE_PAD_NT
# on each side. A read votes at a site if its alignment goes _SITE_SPAN_NT beyond that
# window on both sides, and its stretch is taken _SITE_SLACK_NT beyond it.
_SITE_GAP_NT = 20
_SITE_PAD_NT = 30
_SITE_SPAN_NT = 20
_SITE_SLACK_NT = 15
_SITE_MAX_READS = 200
_SITE_FLANK_NT = 100


# ── Public ─────────────────────────────────────────────────────────────────────

def _problem_start0(p: dict) -> int:
    """0-based start used to order problems for sequential apply (see loop below)."""
    start1 = int(p.get("start", p.get("old_start", p.get("candidate_start", 1))))
    return start1 - 1


def repair_cds_local_consensus(
    config: dict,
    record,
    problems: list[dict],
    outdir: Path,
    mode: str = "suggest",
    audit_log: Path | None = None,
) -> list[dict]:
    """Repair each CDS in *problems* using read-based local consensus.

    Parameters
    ----------
    config:     loaded config.yaml dict
    record:     SeqRecord; modified in-place when mode="apply"
    problems:   list of problem dicts from find_cds_refinement_candidates() or
                find_missing_cds_candidates(); must have fields gene, start (1-based),
                end (0-based exclusive), strand, internal_stop_count (or old_* variants)
    outdir:     pipeline output directory
    mode:       "diagnose" | "suggest" (default) | "apply"
    audit_log:  path to JSONL; defaults to <outdir>/05_local_consensus/audit_log.jsonl
    Returns list of audit entries written this call.
    """
    outdir = Path(outdir)
    step_name = safe_get(config, ["output", "step_dirs", "local_consensus"], "05_local_consensus")
    step_dir = outdir / step_name
    step_dir.mkdir(parents=True, exist_ok=True)

    if audit_log is None:
        audit_log = step_dir / "audit_log.jsonl"

    lc = safe_get(config, ["local_consensus"], {})
    flank_bp          = int(  safe_get(lc,     ["flank_bp"],               200))
    min_mq            = int(  safe_get(lc,     ["min_mq"],                  20))
    min_depth         = int(  safe_get(lc,     ["min_depth"],                5))
    maj_freq          = float(safe_get(lc,     ["maj_freq"],               0.70))
    mafft_max_reads   = int(  safe_get(lc,     ["mafft_max_reads"],        500))
    gap_col_thr       = float(safe_get(lc,     ["mafft_gap_col_threshold"], 0.50))
    max_n_frac        = float(safe_get(lc,     ["max_n_fraction"],          0.05))
    threads           = int(  safe_get(lc,     ["threads"],                  8))
    tblastn_evalue    = float(safe_get(lc,     ["tblastn_evalue"],          1e-5))
    shift_nt          = int(  safe_get(lc,     ["shift_nt"],                60))
    length_tol_frac   = float(safe_get(lc,     ["length_tol_frac"],         0.15))
    max_stops_in_read = int(  safe_get(lc,     ["max_stops_in_read"],        0))
    min_identity_pct  = float(safe_get(lc,     ["min_identity_pct"],        70.0))
    min_read_pident   = float(safe_get(lc,     ["min_read_pident"],         75.0))
    valley_ratio      = float(safe_get(lc,     ["pident_valley_ratio"],     0.25))
    scaffold_min_id   = float(safe_get(lc,     ["scaffold_min_identity_pct"], 98.0))
    genetic_code      = int(  safe_get(config, ["project", "genetic_code"],  5))
    circular = safe_get(config, ["project", "topology"], "circular") == "circular"
    consensus_candidate = str(safe_get(lc, ["consensus_candidate"], "off"))
    consensus_margin    = int(safe_get(lc, ["consensus_detect_margin_nt"], 30))
    if consensus_candidate not in _CONSENSUS_MODES:
        raise ValueError(f"local_consensus.consensus_candidate must be one of "
                         f"{', '.join(_CONSENSUS_MODES)}, not {consensus_candidate!r}")

    # What apply may write: the genes of apply_genes and, unless the review is
    # waived, only the candidates approved in a suggest run. A candidate built
    # outside them is logged (NOT_SELECTED, NOT_APPROVED) and not written.
    selected_genes, approved = apply_approval(config, mode)
    approved_sites = {str(x) for x in safe_get(lc, ["approved_two_base_sites"], None) or []}

    reads_cfg   = safe_get(config, ["reads"], {})
    technology  = safe_get(reads_cfg, ["technology"], "hifi")
    reads_paths = _resolve_reads(reads_cfg)
    preset      = _MINIMAP2_PRESETS[technology]

    ref_gb       = safe_get(config, ["input", "reference_gb"], None)
    ref_proteins = _load_ref_proteins(Path(ref_gb), genetic_code) if ref_gb else {}

    global _RUN_ID
    _RUN_ID = f"{datetime.utcnow():%Y%m%dT%H%M%S}-{uuid.uuid4().hex[:6]}"
    versions       = _tool_versions()
    if consensus_candidate != "off":
        versions["racon"] = _racon_version()
    audit_entries: list[dict] = []
    summary_rows:  list[dict] = []
    scaffold_ids:  list[tuple[str, float]] = []

    genome_fa = step_dir / "genome.fa"
    genome_fa.write_text(f">{record.id}\n{str(record.seq).upper()}\n")

    # The molecule as it arrived, before any repair in this loop. Every region is
    # extracted from this copy, not from the mutating record: with flank_bp of
    # context, a gene's region reaches into its neighbours, so extracting from the
    # record made one gene's repair the alignment anchor of the next. In the
    # stingless bee run that flipped COX3 from APPLIED to REJECTED_NO_BOUNDARY_FIT —
    # identical reads (9106 fetched, 93 past the filters), consensus from 0 stops
    # and 1.9% Ns to 14 stops and 22% Ns — because ATP6's repair had rewritten
    # 184 nt inside COX3's flank. It also made the step order-dependent.
    pristine_seq = record.seq

    # The protein of each CDS as it came in, as the yardstick for the [9] gate: a
    # candidate only goes in if it is not worse than the annotation it replaces,
    # measured against the SAME reference. Collected here, from the intact molecule
    # and before the loop, because the record changes as genes are applied — the
    # comparison has to be against what the curator has today, not against the
    # result of a neighbouring repair in this same run.
    annotated_proteins = _proteins_from_record(record, genetic_code)

    # Where the reads split between two bases, on the molecule as it arrived. The
    # terminal stop check uses the same mapping while the molecule stays as it is.
    sites: list[dict] = []
    molecule_cmds: list[str] = []
    if reads_paths:
        cut = _cut_outside_cds(record) if circular else 0
        bam, molecule_cmds = _map_molecule(str(record.seq).upper(), cut, reads_paths, preset,
                                           min_mq, step_dir, threads, versions)
        sites, scanned, used = two_base_sites.scan(bam, record, cut, circular, min_depth,
                                                   genetic_code)
        entry = _make_entry("(molecule)", "TWO_BASE_SITES", "DIAGNOSE_ONLY", versions,
                            molecule_cmds, 0, 0,
                            evidence_extra={"type": "reads_pileup_whole_molecule",
                                            "positions_scanned": scanned,
                                            "reads_fraction_used": round(used, 4),
                                            "sites": sites})
        _append_audit(audit_log, entry)
        audit_entries.append(entry)

    # The racon consensus of the whole molecule, computed once on the molecule as it
    # arrived. A circular molecule is cut outside every CDS first (as the terminal stop
    # check does): racon treats the sequence as linear, and the consensus near an end
    # is the one it gets wrong. With rescue_detect, every annotated CDS the consensus
    # disagrees with (±consensus_detect_margin_nt) that nothing else flagged becomes a
    # problem too.
    racon_seq, racon_cmds, racon_cut = None, [], 0
    # The reads on the molecule racon polished, mapped once, when a first candidate
    # from it has passed the gates and has to be compared with them.
    racon_bam = step_dir / "racon" / "reads_vs_molecule.bam"
    racon_map_cmds: list[str] = []
    if consensus_candidate != "off" and reads_paths:
        backbone = str(pristine_seq).upper()
        racon_cut = _cut_outside_cds(record) if circular else 0
        racon_seq, racon_cmds = _racon_consensus(
            backbone[racon_cut:] + backbone[:racon_cut], reads_paths, preset,
            step_dir / "racon", threads)
        if consensus_candidate == "rescue_detect":
            problems = problems + _consensus_diff_problems(
                record, racon_seq, consensus_margin, genetic_code, circular,
                {_normalize_token(p["gene"]) for p in problems}, ref_proteins)

    # Downstream-most annotation first. This does not keep input coordinates valid
    # in the record: [0] may anchor a gene far from its annotation, so a splice
    # already applied can lie upstream of the next one. Whatever is measured on the
    # input molecule goes through _lift before it touches the record.
    problems = sorted(problems, key=_problem_start0, reverse=True)
    splices: list[tuple[int, str, str]] = []

    def _repair_one(p, racon_src, audit_log, audit_entries):
        gene     = p["gene"]
        gene_dir = step_dir / gene if racon_src is None else step_dir / gene / "racon"
        gene_dir.mkdir(parents=True, exist_ok=True)
        # A candidate of an earlier run must not pass for this one's.
        for stale in (f"{gene}_candidate.fa", f"{gene}_candidate_protein.fa"):
            (gene_dir / stale).unlink(missing_ok=True)

        start1     = int(p.get("start", p.get("old_start", p.get("candidate_start", 1))))
        end0       = int(p.get("end",   p.get("old_end",   p.get("candidate_end", len(record.seq)))))
        start0     = start1 - 1
        strand_raw = p.get("strand", p.get("old_strand", p.get("candidate_strand", "+")))
        strand     = 1 if strand_raw in (1, "+") else -1
        ann_s0, ann_e0, ann_strand = start0, end0, strand  # the annotation, before [0]
        stops_bef  = int(p.get("internal_stop_count", p.get("old_internal_stop_count", 0)))
        # The refinement's own reason is what actually sent the gene here:
        # INTERNAL_STOP, COORD_SHIFT, INCOMPLETE_LENGTH or INCOMPLETE_COVERAGE
        # from cds_refinement_candidates.tsv. A row from
        # missing_gene_candidates.tsv has no such column, and that is the only
        # case where the gene really was absent from the annotation.
        #
        # Until now this label was "PROBLEM_INTERNAL_STOP" if stops_bef > 0 else
        # "MISSING", i.e. the stop count and nothing else, so it read "MISSING"
        # for every gene with a clean frame — boundary shifts and truncations
        # included. Over the three runs in this repository that made all 70
        # entries that got as far as building a candidate claim an absent gene;
        # every one of them was in fact a COORD_SHIFT on an annotated gene.
        prob_reason = str(p.get("problem_reason", "") or "") or None
        prob_type   = prob_reason or "GENE_ABSENT"

        # The decisions below used to test prob_type == "MISSING", which was
        # the stop count and not the label's meaning. They keep reading the stop
        # count, under its own name, so relabelling moves nothing.
        no_internal_stop = stops_bef == 0

        if gene not in ref_proteins:
            entry = _make_entry(gene, prob_type, "SKIPPED_NO_REFERENCE", versions, [],
                                stops_bef, stops_bef)
            _append_audit(audit_log, entry)
            audit_entries.append(entry)
            return

        if not reads_paths:
            entry = _make_entry(gene, prob_type, "SKIPPED_NO_READS", versions, [],
                                stops_bef, stops_bef)
            _append_audit(audit_log, entry)
            audit_entries.append(entry)
            return

        # ── [0] tblastn coordinate re-anchoring — ALL problem types ─────────
        # Runs for GENE_ABSENT/INCOMPLETE_* too. Those arrive carrying the
        # truncated annotation's own coordinates (delta_start=delta_end=0 from
        # refinement), so splicing on them excises a short span and inserts a
        # reference-length consensus, duplicating the stretch of gene already
        # present downstream.
        # The excised span must match the gene's real extent in the assembly, and
        # tblastn of the reference protein is what establishes it. When tblastn
        # finds nothing the gene is genuinely absent (or the reference is too
        # divergent): coords_confirmed stays False and step [9] refuses to touch
        # the record rather than splicing on unverified coordinates.
        prot_fa  = gene_dir / f"{gene}_ref.fa"
        prot_seq = ref_proteins[gene].rstrip("*")
        prot_fa.write_text(f">{gene}\n{prot_seq}\n")

        tblastn_tsv = gene_dir / "tblastn.tsv"
        cmds = []
        # SEG masks the low-complexity stretches of the protein: ND6 of B. terrestris
        # with a run of Ns had no hit. Short reads are chosen by the place of the gene,
        # so for them the search is repeated without it. Not for long reads: the anchor
        # also sets their identity floor, and without SEG the repair of ND6 of
        # A. mellifera was lost (benchmark, 2026-12-23).
        for seg in ((True, False) if technology == "illumina" else (True,)):
            cmds.append(_run_tblastn(prot_fa, genome_fa, genetic_code, tblastn_tsv,
                                     threads, ANCHOR_TBLASTN_EVALUE, seg))
            coords = _best_tblastn_coords(tblastn_tsv, len(prot_seq))
            coords_confirmed = (
                coords is not None
                and best_hit_coverage(tblastn_tsv, len(prot_seq)) >= ANCHOR_MIN_COV
            )
            if coords_confirmed:
                break
        # The span is NOT clamped at the neighbour boundary here, although the
        # trigger and QC do it. Here it is what the splice **excises**, and
        # shortening the span without shortening the candidate inserts more than it
        # removes: measured on the stingless bee contig, clamping the anchor took
        # 810 nt off the COX1 span (1560 → 750) against a 1560 nt candidate,
        # inflating the molecule from 19,479 to 20,289 bp, duplicating coding
        # sequence. For the neighbour, the right
        # mechanism already exists: _snap_out_of_rna in step [9], which slides both
        # spans together and so does not duplicate.
        if coords_confirmed:
            new_s0, new_e0, new_strand = coords
            start0 = max(0, new_s0)
            end0   = min(len(pristine_seq), new_e0)
            strand = new_strand

        # ── [1] extract assembly region ───────────────────────────────────────
        target_fa = gene_dir / "region.fa"
        reg_start0, reg_end0, cds_in_start, cds_in_end = _extract_region(
            pristine_seq, start0, end0, flank_bp, target_fa, gene
        )
        bam_path     = gene_dir / "mapped.filtered.bam"
        ref_name     = f"region_{gene}"
        region_label = f"{record.id}:{reg_start0}-{reg_end0}"

        # Short reads of a gene whose place is known are chosen by where they map, not
        # by the protein: see _mapped_reads.
        by_mapping = technology == "illumina" and coords_confirmed and racon_src is None
        n_fills: list[tuple[int, int, str]] = []
        if by_mapping:
            fill_cmds, n_fills = _fill_n_runs(target_fa, reads_paths, preset, threads,
                                              min_mq, min_depth, maj_freq)
            cmds = cmds + fill_cmds

        def in_region(pos: int) -> int:
            """A position of the region as extracted, in region.fa after the fills."""
            return pos + sum(len(f) - (e - s) for s, e, f in n_fills if e <= pos)

        # ── [2] map reads to assembly region ─────────────────────────────────
        cmds_map = [] if racon_src is not None else _map_region(
            reads_paths, preset, target_fa, bam_path, threads, min_mq, versions)
        cmds = cmds + cmds_map

        # ── [3] extract mapped reads → reads_candidate.fa ────────────────────
        reads_fa = gene_dir / "reads_candidate.fa"
        # With the racon consensus there is no BAM: the stretch of it that matches the
        # region goes in as pseudo-reads, and everything from [4] on is the same.
        n_reads_fetched = (_extract_reads_from_bam(bam_path, ref_name, reads_fa)
                           if racon_src is None
                           else _write_racon_reads(target_fa, racon_src, reads_fa))

        if n_reads_fetched == 0:
            entry = _make_entry(gene, prob_type,
                                "SKIPPED_NO_READS_IN_BAM" if racon_src is None
                                else "SKIPPED_NO_RACON_SEGMENT", versions, cmds,
                                stops_bef, stops_bef,
                                evidence_extra={"region": region_label})
            _append_audit(audit_log, entry)
            audit_entries.append(entry)
            return

        # ── [3b] start past a stop upstream of the reference protein ─────────
        # See _start_past_upstream_stop. The sequence is not touched: only where
        # the CDS starts.
        shift = None
        if (racon_src is None and prob_type == "INTERNAL_STOP" and coords_confirmed
                and strand == ann_strand):
            shift = _start_past_upstream_stop(str(pristine_seq).upper(), ann_s0, ann_e0,
                                              strand, tblastn_tsv, genetic_code)
        if shift is not None:
            new_s0, new_e0, stop_i, start_i, w0, w1 = shift
            counts, strands = _reads_over_window(bam_path, ref_name,
                                                 in_region(w0 - reg_start0),
                                                 in_region(w1 - reg_start0), min_mq)
            depth = sum(counts.values())
            asm_w = str(pristine_seq[w0:w1]).upper()
            n_asm = counts.get(asm_w, 0)
            if depth >= min_depth and n_asm / depth >= maj_freq \
                    and len(strands.get(asm_w, ())) == 2:
                new_cds = str(pristine_seq[new_s0:new_e0] if strand == 1
                              else pristine_seq[new_s0:new_e0].reverse_complement()).upper()
                cand_id = _candidate_id(gene, strand, str(pristine_seq[ann_s0:ann_e0]),
                                        new_cds)
                action = _decide(mode, gene, cand_id, selected_genes, approved)
                if action == "APPLIED":
                    _move_cds_start(record, gene, *(_lift(x, splices) for x in
                                                    (ann_s0, ann_e0, new_s0, new_e0)))
                entry = _make_entry(
                    gene, prob_type, action, versions, cmds, stops_bef, 0,
                    evidence_extra={
                        "type": "start_past_upstream_stop",
                        "region": region_label,
                        "old_coords": f"{record.id}:{ann_s0}-{ann_e0}:"
                                      f"{'+' if strand == 1 else '-'}",
                        "new_coords": f"{record.id}:{new_s0}-{new_e0}:"
                                      f"{'+' if strand == 1 else '-'}",
                        "trimmed_nt": (ann_e0 - ann_s0) - (new_e0 - new_s0),
                        "upstream_stop_codon_offset_nt": stop_i,
                        "new_start_codon": new_cds[:3],
                        "reads_window": f"{record.id}:{w0}-{w1}",
                        "assembly_window": asm_w,
                        "reads_supporting": n_asm,
                        "reads_spanning": depth,
                        "problem_reason": prob_reason,
                        **_approval_note(mode, action, approved),
                    },
                    candidate={"candidate_id": cand_id,
                               "sequence_nt": new_cds, "length_nt": len(new_cds),
                               "length_aa": len(new_cds) // 3, "internal_stops": 0,
                               "terminal_stop": "yes" if _is_stop(new_cds[-3:], genetic_code)
                               else "no", "fasta_path": None})
                _append_audit(audit_log, entry)
                audit_entries.append(entry)
                summary_rows.append({"gene": gene, "problem": prob_type, "action": action,
                                     "stops_before": stops_bef, "stops_after": 0,
                                     "n_fraction": 0.0, "length_nt": len(new_cds),
                                     "candidate_id": cand_id})
                return

        anchor_pident = _anchor_pident(tblastn_tsv) if coords_confirmed else None
        cds_window = None
        if by_mapping:
            filtered_seqs = _mapped_reads(bam_path, ref_name, strand)
            n_hits = n_filtered = None  # neither filter ran
            pident_info = {"read_selection": "mapping",
                           "n_runs_filled": [{"region_pos": s, "run_nt": e - s,
                                              "filled_nt": len(f)} for s, e, f in n_fills]}
            region_len = in_region(reg_end0 - reg_start0)
            lo, hi = in_region(cds_in_start), in_region(cds_in_end)
            if strand == -1:
                lo, hi = region_len - hi, region_len - lo
            cds_window = (max(0, lo - 3 * READ_MARGIN_CODONS),
                          min(region_len, hi + 3 * READ_MARGIN_CODONS))
        else:
            # ── [4] tblastn protein vs reads ─────────────────────────────────────
            hits_tsv = gene_dir / "hits_vs_reads.tsv"
            tblastn_reads_cmd = _run_tblastn_vs_reads(
                prot_fa, reads_fa, genetic_code, hits_tsv, _READS_TBLASTN_EVALUE,
                max(n_reads_fetched, 1),
            )
            cmds.append(tblastn_reads_cmd)

            # ── [5] pident filter + extract aligned regions from reads ────────────
            read_floor = (min_read_pident if anchor_pident is None
                          else min(min_read_pident, anchor_pident - READ_PIDENT_BELOW_ANCHOR_PP))
            pident_cutoff, min_hsp_len, pident_info = _find_pident_cutoff(
                hits_tsv, read_floor, valley_ratio
            )
            pident_info = {**pident_info, "read_pident_floor": round(read_floor, 1),
                           "anchor_pident": anchor_pident}
            hit_regions = _extract_hit_regions(
                reads_fa, hits_tsv, len(prot_seq), pident_cutoff, min_hsp_len
            )
            n_hits = len(hit_regions)

            if n_hits == 0:
                # A gene that reached here with a clean frame has no read evidence to
                # repair from: likely absent or too divergent. A gene flagged for
                # internal stops already had confirmed assembly coordinates before
                # this check, so for it the absence of hits is only a skip.
                no_hit_action = (
                    "REJECTED_NO_READ_EVIDENCE" if no_internal_stop
                    else "SKIPPED_NO_TBLASTN_HIT_IN_READS"
                )
                entry = _make_entry(gene, prob_type, no_hit_action, versions, cmds,
                                    stops_bef, stops_bef,
                                    evidence_extra={
                                        "region": region_label,
                                        "reads_fetched_from_bam": n_reads_fetched,
                                        "reads_with_tblastn_hit": 0,
                                        **pident_info,
                                    })
                _append_audit(audit_log, entry)
                audit_entries.append(entry)
                return

            # ── [6] filter by internal stops (3 frames) ───────────────────────────
            filtered_seqs = _filter_reads_by_stops(hit_regions, genetic_code, max_stops_in_read)
            n_filtered = len(filtered_seqs)

            if n_filtered == 0:
                entry = _make_entry(gene, prob_type, "SKIPPED_NO_READS_PASS_FILTER", versions, cmds,
                                    stops_bef, stops_bef,
                                    evidence_extra={
                                        "region": region_label,
                                        "reads_fetched_from_bam": n_reads_fetched,
                                        "reads_with_tblastn_hit": n_hits,
                                        "reads_passing_stop_filter": 0,
                                        "max_stops_in_read": max_stops_in_read,
                                        **pident_info,
                                    })
                _append_audit(audit_log, entry)
                audit_entries.append(entry)
                return

        # ── [7] MAFFT + majority consensus ────────────────────────────────────
        # The anchor goes in the gene's coding orientation, the one
        # _extract_hit_regions returns the read regions in. region.fa is the
        # molecule's plus strand because minimap2 maps against it and the BAM
        # coordinates have to mean something, so for a minus-strand gene the two
        # disagree and --addfragments has to place reverse-complemented fragments
        # against the anchor. It usually got away with it, because the fragments
        # are nearly identical to each other, but in the stingless bee's COX2 it did
        # not: the 489 fragments split into two registers (295 at column 416, 189
        # at column 73) and the consensus came out 964 nt with 15% Ns and 10
        # internal stops, rejected. With the anchor turned around, all 489 start
        # at column 200 -- flank_bp, exactly where the gene begins in the region
        # -- and the consensus is 675 nt, 0.9% Ns, 225 aa, 0 stops: the length of
        # the tblastn span and of the reference protein.
        anchor_fa = _coding_anchor(target_fa, gene_dir, gene, strand)
        consensus_nt, mafft_cmd, n_mafft, split_sites, unsupported = _mafft_consensus(
            filtered_seqs, anchor_fa, gene_dir, threads,
            gap_col_thr, maj_freq, min_depth, mafft_max_reads, cds_window,
        )
        cmds.append(mafft_cmd)

        if not consensus_nt:
            entry = _make_entry(gene, prob_type, "SKIPPED_NO_CONSENSUS", versions, cmds,
                                stops_bef, stops_bef,
                                evidence_extra={
                                    "region": region_label,
                                    "reads_fetched_from_bam": n_reads_fetched,
                                    "reads_with_tblastn_hit": n_hits,
                                    "reads_passing_stop_filter": n_filtered,
                                    **pident_info,
                                })
            _append_audit(audit_log, entry)
            audit_entries.append(entry)
            return

        # ── [8] boundary shift scan ───────────────────────────────────────────
        best_seq = _scan_boundary_shifts(
            consensus_nt, prot_seq, genetic_code, shift_nt, length_tol_frac
        )

        if best_seq is None:
            val_raw = _validate_candidate(consensus_nt, genetic_code, ref_proteins[gene])
            entry = _make_entry(gene, prob_type, "REJECTED_NO_BOUNDARY_FIT", versions, cmds,
                                stops_bef, val_raw["internal_stops"],
                                evidence_extra={
                                    "region": region_label,
                                    "reads_fetched_from_bam": n_reads_fetched,
                                    "reads_with_tblastn_hit": n_hits,
                                    "reads_passing_stop_filter": n_filtered,
                                    "max_stops_in_read": max_stops_in_read,
                                    "mafft_gap_col_threshold": gap_col_thr,
                                    "consensus_n_fraction": val_raw["n_fraction"],
                                    "ref_protein_identity_pct": val_raw.get("identity_pct"),
                                    "ref_protein_coverage_pct": val_raw.get("coverage_pct"),
                                    **pident_info,
                                })
            _append_audit(audit_log, entry)
            audit_entries.append(entry)
            return

        scan_seq = best_seq
        best_seq = _extend_to_stop(consensus_nt, scan_seq, genetic_code)
        codons_past_scan = max(0, (len(best_seq) - len(scan_seq)) // 3 - 1)

        # ── [8b] blastn anchoring fallback ───────────────────────────────────
        # tblastn of the reference protein can miss the gene in the assembly when
        # the reference is divergent (ND2/ND3 vs a congeneric reference). The candidate,
        # though, was built from the sample's own reads: blastn of it against the
        # assembly is a nucleotide search between near-identical sequences, far
        # more sensitive than a protein search across a genus boundary, and it
        # establishes the span to excise without needing a closer reference.
        # Only runs when [0] found nothing. If blastn also finds nothing, the gene
        # is genuinely absent from the assembly (stingless bee ND2: the candidate is
        # 98% identical to the reference protein over its full length, yet has no
        # tblastn hit anywhere in the contig), so recovering it would be an
        # insertion at a junction this module does not establish — step [9] still
        # refuses to splice.
        anchor_method = "tblastn_ref_protein" if coords_confirmed else None
        if not coords_confirmed:
            anchor_fa = gene_dir / f"{gene}_candidate_anchor.fa"
            anchor_fa.write_text(f">{gene}_candidate\n{best_seq}\n")
            blastn_tsv = gene_dir / "blastn_candidate.tsv"
            blastn_cmd = _run_blastn(anchor_fa, genome_fa, blastn_tsv, tblastn_evalue)
            cmds.append(blastn_cmd)
            bcoords = _best_blastn_coords(blastn_tsv, len(best_seq))
            if bcoords is not None:
                new_s0, new_e0, new_strand = bcoords
                start0 = max(0, new_s0)
                end0   = min(len(pristine_seq), new_e0)
                strand = new_strand
                coords_confirmed = True
                anchor_method = "blastn_candidate_vs_assembly"

        # ── [9] validate + write + apply ──────────────────────────────────────
        # Where this candidate will land relative to the molecule's RNA features,
        # computed before the splice and on the record as it stands now (_lift
        # carries the coordinates to it). A window reaching into a flanking RNA
        # feature slides out of it first. The audit log gives the span in the input
        # molecule (splice_coords) and in the record the splice uses
        # (record_splice_coords).
        rna_ctx = {}
        crosses_origin = False
        incomplete = None
        stop = None
        splice_footprint = None
        lift_s = lift_e = 0  # record minus input, at each end of the span
        if coords_confirmed:
            # The boundary scan trims up to shift_nt from each end of the consensus,
            # so the candidate need not start or end where the anchor does. Splicing
            # on the anchor span then deletes (or duplicates) the difference:
            # B. terrestris ND1, anchor 21474..22395 (921 nt) against a 906 nt
            # candidate that starts 15 nt in — the splice deleted the 15 nt between
            # tRNA-Leu2 and ND1, in a control run with no error to repair.
            anchor_span = (start0, end0)
            best_seq, scan_seq, lo, hi, splice_footprint = _place_candidate(
                consensus_nt, scan_seq, prot_seq, genetic_code, pristine_seq,
                anchor_span, strand, shift_nt, length_tol_frac, circular,
                record, splices)
            codons_past_scan = max(0, (len(best_seq) - len(scan_seq)) // 3 - 1)
            crosses_origin = splice_footprint == "crosses_origin"
            start0 = start0 if lo is None else lo
            end0 = end0 if hi is None else hi
            five_placed, three_placed = ((lo is not None, hi is not None) if strand == 1
                                         else (hi is not None, lo is not None))
            # Measured on the input molecule up to here; the checks below and the
            # splice work on the record.
            lift_s = _lift(start0, splices) - start0
            lift_e = _lift(end0, splices) - end0
            if splices:
                plus = (best_seq if strand == 1
                        else str(Seq(best_seq).reverse_complement())).upper()
                now = str(record.seq).upper()
                if lo is not None:
                    lift_s = _settle_on_record(now, start0 + lift_s, plus, True) - start0
                if hi is not None:
                    lift_e = _settle_on_record(now, end0 + lift_e, plus, False) - end0
            start0, end0 = start0 + lift_s, end0 + lift_e
            # Where the reads put an end of the gene, an RNA it overlaps is the
            # prediction to doubt, not the gene: sliding there moves a correct gene
            # off its place (A. mellifera COX2 by 2 nt, N. vectensis ND4L by 42, in
            # control runs with no error). The overlap stays in the audit as
            # rna_boundary_conflict.
            rna_shift = 0
            if not (five_placed or three_placed):
                start0, end0, rna_shift = _snap_out_of_rna(
                    record, start0, end0, len(best_seq)
                )
            # A stop the reads gave that the next RNA claims after a T or TA: the
            # gene ends there (_full_stop_after refuses the same stop on the
            # assembly's side). Only where the reads placed this end. A stop with
            # nothing before the RNA is not cut: added by _extend_to_stop, it is
            # already gone (_place_candidate); from the scan, it stays.
            if three_placed and _is_stop(best_seq[-3:], genetic_code):
                s3 = end0 - 3 if strand == 1 else start0
                before = _bases_before_rna(record, s3, s3 + 3, strand, best_seq[-3:])
                if before:
                    incomplete = best_seq[len(best_seq) - 3:len(best_seq) - 3 + before]
                    best_seq = best_seq[:len(best_seq) - 3 + before]
                    if strand == 1:
                        end0 -= 3 - before
                    else:
                        start0 += 3 - before
            # An end left on the anchor, which stops short of the stop the assembly
            # has right after it: the candidate brings its own, so the assembly's goes
            # into the span, or the two would sit side by side.
            elif not three_placed and _is_stop(best_seq[-3:], genetic_code):
                last = record.seq[end0 - 3:end0] if strand == 1 \
                    else record.seq[start0:start0 + 3].reverse_complement()
                if not _is_stop(str(last).upper(), genetic_code) \
                        and _full_stop_after(record, start0, end0, strand, genetic_code):
                    if strand == 1:
                        end0 += 3
                    else:
                        start0 -= 3
            # The consensus comes out in whole codons, so a gene with a truncated
            # stop (T or TA completed by polyadenylation) ends at its last sense
            # codon, and the T stays in the assembly between the candidate and the
            # next RNA. When that is exactly what is left before the RNA, the base
            # belongs to the gene: it goes into the candidate and the splice window.
            # COX2 of both fish samples: 690 nt + the T before tRNA-Lys = the
            # 691 nt of the reference.
            #
            # The same holds for a complete stop the reads did not give: the
            # candidate ends at the last sense codon and the TAA stays in the
            # assembly right after it, so the applied CDS came out without its stop
            # (B. terrestris COX1, 1557 nt for 1560). Taken only when this end is the
            # candidate's own — on the anchor "right after" is not right after it.
            if incomplete is None and not _is_stop(best_seq[-3:], genetic_code) \
                    and three_placed:
                stop = _full_stop_after(record, start0, end0, strand, genetic_code)
                if stop:
                    best_seq += stop
                    if strand == 1:
                        end0 += 3
                    else:
                        start0 -= 3
            if incomplete is None and not _is_stop(best_seq[-3:], genetic_code):
                incomplete = _incomplete_stop_to_rna(record, start0, end0, strand)
                if incomplete:
                    best_seq += incomplete
                    if strand == 1:
                        end0 += len(incomplete)
                    else:
                        start0 -= len(incomplete)
            rna_ctx = _rna_context(record, start0, start0 + len(best_seq))
            rna_ctx["rna_boundary_snap_nt"] = rna_shift
        # How much the candidate inserts over what the splice excises. See
        # LENGTH_BUDGET_MAX_RATIO: above the limit the gene is duplicating.
        budget_ratio = (round(len(best_seq) / (end0 - start0), 3)
                        if end0 > start0 else None)
        val       = _validate_candidate(best_seq, genetic_code, ref_proteins[gene])
        stops_aft = val["internal_stops"]
        n_frac    = val["n_fraction"]
        # The candidate is the consensus trimmed at each end (plus a stop taken
        # from the molecule), so its first bases place the sites in it.
        cand_off = consensus_nt.find(best_seq[:30])
        consensus_sites = [
            {"candidate_pos": (site["consensus_pos"] - cand_off + 1
                               if cand_off >= 0 else None), **site}
            for site in split_sites
            if cand_off < 0 or cand_off <= site["consensus_pos"] < cand_off + len(best_seq)
        ]
        # Bases of the candidate no read supports; unplaced, all of them count.
        unsupported_nt = sum(1 for i in unsupported
                             if cand_off < 0 or cand_off <= i < cand_off + len(best_seq))

        # Identity of the candidate with the assembly stretch it replaces. It tells
        # whether the scaffold is the same molecule the reads came from: repairing
        # stops and boundaries changes few bases, so a good candidate stays above
        # 99%. Systematic divergence across all genes means another molecule.
        scaffold_id = None
        if coords_confirmed and end0 > start0:
            span = pristine_seq[start0 - lift_s:end0 - lift_e]
            if strand == -1:
                span = str(Seq(str(span)).reverse_complement())
            scaffold_id = _nt_identity(str(span), best_seq)
            if scaffold_id is not None:
                scaffold_ids.append((gene, scaffold_id))

        # Another gene's CDS under the splice: see OTHER_CDS_MAX_FRACTION.
        other_cds = (_other_cds_in_span(record, gene, start0, end0)
                     if coords_confirmed and end0 > start0 else None)
        other_cds_frac = round(other_cds[1] / (end0 - start0), 3) if other_cds else 0.0

        identity_pct = val.get("identity_pct")
        coverage_pct = val.get("coverage_pct")

        # A candidate cannot be worse than the annotation it replaces, measured
        # against the SAME reference. None of the other gates covers this: they look
        # at the candidate alone, and a bad candidate may have no internal stop, may
        # pass min_identity_pct and may have confirmed coordinates. Measured on the
        # COX3 of a fish sample: tblastn of the reference covered the whole annotated gene at
        # 98.9%, and the candidate came out at 87.4% identity and 88.9% coverage,
        # having lost its first 29 codons — the read pool was NUMT. This is the
        # criterion that separated the 11 candidates of both fish samples
        # without exception; the coverage floor of the pident cutoff does not,
        # because in the other sample's COX3 it stayed at 0.954 and the candidate was
        # worse still.
        #
        # Coverage enters as distance from 100%, not raw: an annotation that runs
        # past the stop codon reaches 101.7% (COX2 of both samples), and as a raw
        # value that would look better than the 100.0% of the candidate that fixes
        # exactly that overrun.
        ann_prot = annotated_proteins.get(_normalize_token(gene))
        ann_identity_pct, ann_coverage_pct = (
            _protein_identity(ref_proteins[gene], ann_prot) if ann_prot else (None, None)
        )
        # A single exemption: a gene with no annotated CDS (ATP8 and ND2 of a
        # stingless bee, absent from the initial consensus), where there is nothing to
        # compare with — it is recovery, not replacement. In particular, there is NO
        # exemption for an annotation with an internal stop: the stop already
        # penalises the annotation's identity, so a true repair always beats it, and
        # across the 13 genes of that bee the margin is wide (annotation 28-89%,
        # candidates 93-100%). Exempting that case would only open a hole — a gene
        # with an internal stop whose read pool was NUMT would pass unmeasured,
        # which is exactly what this gate exists to prevent.
        # The codons _extend_to_stop added are the gene's own end as the reads give
        # it, not a drift from the reference's length: coverage is judged without them.
        gate_coverage_pct = (None if coverage_pct is None else
                             coverage_pct - 100.0 * codons_past_scan / len(prot_seq))
        worse_by_reference = (
            ann_identity_pct is not None and identity_pct is not None
            and ann_coverage_pct is not None and gate_coverage_pct is not None
            and (identity_pct < ann_identity_pct
                 or abs(round(gate_coverage_pct, 1) - 100.0)
                 > abs(ann_coverage_pct - 100.0))
        )

        # Second ruler, independent of the reference: a candidate that **shortens**
        # the annotation must not drop the stop codon it had. Cutting a gene before
        # its own stop is a structural regression, whatever the reference says —
        # and here the reference does not help, because it may itself be truncated
        # (the REFCUT case in test_worse_than_annotation.py).
        #
        # The shortening condition is what separates this from a legitimate repair:
        # when the candidate is LONGER, the annotation's stop was premature and
        # reading through it is exactly the fix — ND4 of one fish sample (annotation
        # 393 aa ending in TAA, candidate 459) and ND5 of another (591 → 607). Across
        # the 13 genes of the stingless bee every candidate is longer than the truncated
        # annotation, so none is affected.
        ann_aa_len = len(ann_prot.rstrip("*")) if ann_prot else None
        cand_aa_len = len(val["aa_seq"].rstrip("*"))
        #
        # A truncated stop counts as a stop. It is what separates the fish COX2
        # from the case this ruler exists to catch: there the annotation's TAA sits
        # 14 nt INSIDE tRNA-Lys, and the candidate ends at the T against the tRNA —
        # the same end as the reference. The earlier reading ("the reference is
        # truncated") contradicted the rule that a CDS does not run through a tRNA.
        #
        # Shortening is counted in sense codons, strictly. The consensus comes out
        # in whole codons and the boundary scan, ranking by identity to a reference
        # protein that has no '*', tends to end at the last sense codon: a candidate
        # with the same sense codons as the annotation, minus only its stop, does not
        # shorten the gene. With <= the ruler refused exactly those, the correct
        # repairs of a substitution that created an internal stop — B. terrestris
        # (benchmark E1) COX3 780 nt and COX1 1557 nt, both identical to the truth,
        # against annotations of 783 and 1560 nt ending in TAA. REFCUT loses five
        # sense codons and is still refused.
        drops_terminal_stop = (
            ann_prot is not None and ann_prot.endswith("*")
            and not (val["terminal_stop"] or incomplete)
            and ann_aa_len is not None and cand_aa_len < ann_aa_len
        )

        worse_than_annotation = worse_by_reference or drops_terminal_stop
        # COORD_SHIFT moves boundaries on reference homology alone: the new CDS has
        # to begin and end like a gene. Heterocephalus ND3 (E6): a correct CDS was
        # traded for a longer one, 6 nt off at the start and ending in no stop, which
        # the rulers above let through. The price: a candidate close to right but
        # still without a stop is refused too, and stays in the audit for review.
        invalid_ends = (
            _invalid_ends(best_seq, val["terminal_stop"], incomplete, genetic_code)
            if prob_type == "COORD_SHIFT" else []
        )
        # An end flush with the edge of the linear sequence (under one codon left)
        # is a gene cut by the linearization: the rest of it is at the other side.
        if invalid_ends and coords_confirmed:
            at_edge = (start0 < 3, len(record.seq) - end0 < 3)
            five_at_edge, three_at_edge = at_edge if strand == 1 else at_edge[::-1]
            invalid_ends = [e for e in invalid_ends
                            if not (five_at_edge if e == "5'" else three_at_edge)]
        identity_floor = (min_identity_pct if anchor_pident is None
                          else min(min_identity_pct, anchor_pident - IDENTITY_BELOW_ANCHOR_PP))

        if stops_aft > 0:
            action = "REJECTED_STOPS_REMAIN"
        elif unsupported_nt:
            action = "REJECTED_LOW_COVERAGE"
        elif n_frac > max_n_frac:
            action = "REJECTED_HIGH_N"
        elif identity_pct is not None and identity_pct < identity_floor:
            action = "REJECTED_LOW_IDENTITY"
        elif not coords_confirmed:
            # Candidate sequence is valid but neither tblastn of the reference
            # protein nor blastn of the candidate locates the gene in the
            # assembly — splice position is unknown; do not modify the record.
            action = "REJECTED_NO_ANCHOR_IN_ASSEMBLY"
        elif crosses_origin:
            # No window of the consensus fits the linear sequence: spliced, the
            # part past its end would be written twice.
            action = "REJECTED_CROSSES_ORIGIN"
        elif other_cds_frac > OTHER_CDS_MAX_FRACTION:
            action = "REJECTED_ANCHOR_ON_OTHER_GENE"
        elif worse_than_annotation:
            action = "REJECTED_WORSE_THAN_ANNOTATION"
        elif invalid_ends:
            action = "REJECTED_INVALID_ENDS"
        else:
            action = None
        # Ties the approval to what would be written and to what it replaces.
        cand_id = _candidate_id(
            gene, strand, str(pristine_seq[start0 - lift_s:end0 - lift_e]), best_seq)
        if action is None:
            action = _decide(mode, gene, cand_id, selected_genes, approved)
        # The sites with two bases under the splice. suggest shows the candidate as the
        # reads' majority gives it; apply writes *to_write*, which keeps the ambiguity
        # codes of the input that were not approved.
        molecule_sites, to_write = [], best_seq
        if coords_confirmed and end0 > start0:
            def plus_strand(s):
                return s if strand == 1 else str(Seq(s).reverse_complement())
            molecule_sites, plus = two_base_sites.in_candidate(
                sites, str(pristine_seq[start0 - lift_s:end0 - lift_e]).upper(),
                start0 - lift_s, plus_strand(best_seq).upper(), approved_sites)
            if any(s["written_base"] != s["candidate_base"] for s in molecule_sites):
                to_write = plus_strand(plus)
        # What the splice would do to the other CDS and RNAs, tried on a copy. apply
        # refuses it; suggest only reports it, since the candidate of the other gene
        # may resolve it.
        regression = {}
        if action in ("APPLIED", "SUGGEST", "DIAGNOSE_ONLY"):
            regression = _neighbour_regression(record, gene, start0, end0, strand,
                                               to_write, genetic_code)
            if regression and action == "APPLIED":
                action = "REJECTED_BREAKS_NEIGHBOUR"

        # A racon candidate that passed the gates is also compared with the reads, at
        # least min_depth of them at each place: the
        # gates measure its protein against the reference, and a base racon got wrong
        # can translate as well as the right one. It is refused unless, at every place
        # where it differs from the stretch it replaces, more than half of the reads
        # spanning it are closer to it than to that stretch. Ties count against: where
        # neither is what the reads have, most of them tie and a stray one would
        # otherwise decide (R. brachyura COX1, 1 read to 0 with 60 ties).
        read_support = None
        if racon_src is not None and action in ("SUGGEST", "APPLIED", "NOT_SELECTED",
                                                "NOT_APPROVED", "DIAGNOSE_ONLY"):
            mol_fa = step_dir / "racon" / "molecule.fa"
            if not racon_map_cmds:
                racon_map_cmds.extend(_map_to_molecule(reads_paths, preset, mol_fa,
                                                       racon_bam, threads))
            cmds = cmds + racon_map_cmds
            mol = str(pristine_seq).upper()
            mol = mol[racon_cut:] + mol[:racon_cut]
            s0 = (start0 - lift_s - racon_cut) % len(mol)
            plus = (best_seq if strand == 1
                    else str(Seq(best_seq).reverse_complement())).upper()
            read_support = _read_support(racon_bam, mol, s0,
                                         s0 + (end0 - lift_e) - (start0 - lift_s), plus,
                                         min_mq)
            for site in read_support:  # back to the coordinates of the input molecule
                at = (site["start"] + racon_cut) % len(mol)
                site["start"], site["end"] = at, at + site["end"] - site["start"]
            if any(x["reads"] < min_depth or 2 * x["reads_for_candidate"] <= x["reads"]
                   for x in read_support):
                action = "REJECTED_READS_DISAGREE"

        # Write candidate FASTA for all non-diagnose outcomes where a valid sequence
        # was built (including REJECTED_NO_ANCHOR_IN_ASSEMBLY for inspection).
        _will_write = action in ("SUGGEST", "APPLIED", "NOT_SELECTED", "NOT_APPROVED",
                                  "DIAGNOSE_ONLY", "REJECTED_BREAKS_NEIGHBOUR",
                                  "REJECTED_LOW_IDENTITY", "REJECTED_NO_ANCHOR_IN_ASSEMBLY",
                                  "REJECTED_ANCHOR_ON_OTHER_GENE",
                                  "REJECTED_WORSE_THAN_ANNOTATION",
                                  "REJECTED_INVALID_ENDS", "REJECTED_CROSSES_ORIGIN",
                                  "REJECTED_READS_DISAGREE")
        if action == "APPLIED" and to_write != best_seq:
            best_seq = to_write
            val = _validate_candidate(best_seq, genetic_code, ref_proteins[gene])
        cand_fa = None
        if mode != "diagnose" and _will_write:
            cand_fa = gene_dir / f"{gene}_candidate.fa"
            cand_fa.write_text(f">{gene}_local_consensus\n{best_seq}\n")
            prot_out = gene_dir / f"{gene}_candidate_protein.fa"
            prot_out.write_text(f">{gene}_local_consensus_protein\n{val['aa_seq']}\n")

        if action == "APPLIED":
            replaced = str(record.seq[start0:end0]).upper()
            _apply_to_record(record, gene, start0, end0, strand, best_seq, genetic_code)
            splices.append((start0, replaced,
                            str(record.seq[start0:start0 + len(best_seq)]).upper()))

        entry = _make_entry(
            gene, prob_type, action, versions, cmds,
            stops_bef, stops_aft,
            evidence_extra={
                "region": region_label,
                "reads_fetched_from_bam": n_reads_fetched,
                "reads_with_tblastn_hit": n_hits,
                "reads_passing_stop_filter": n_filtered,
                "reads_used_in_mafft": n_mafft,
                "max_stops_in_read": max_stops_in_read,
                "mafft_gap_col_threshold": gap_col_thr,
                "min_depth": min_depth,
                "consensus_n_fraction": n_frac,
                "unsupported_nt": unsupported_nt,
                "min_identity_floor": round(identity_floor, 1),
                "two_base_sites": consensus_sites,
                "molecule_two_base_sites": molecule_sites,
                "problem_reason": prob_reason,
                "assembly_coords_confirmed": coords_confirmed,
                "anchor_method": anchor_method,
                "splice_coords": f"{record.id}:{start0 - lift_s}-{end0 - lift_e}:"
                                 f"{'+' if strand == 1 else '-'}",
                "record_splice_coords": f"{record.id}:{start0}-{end0}:"
                                        f"{'+' if strand == 1 else '-'}",
                "splice_footprint": splice_footprint,
                "anchor_span": (f"{anchor_span[0]}-{anchor_span[1]}"
                                if splice_footprint else None),
                "excised_span_nt": end0 - start0,
                "scaffold_identity_pct": scaffold_id,
                "other_cds_in_splice": f"{other_cds[0]}:{other_cds[1]}" if other_cds else None,
                "other_cds_fraction": other_cds_frac,
                "inserted_length_nt": len(best_seq),
                "candidate_codons_past_scan_window": codons_past_scan,
                "length_delta_nt": len(best_seq) - (end0 - start0),
                "length_budget_ratio": budget_ratio,
                "length_budget_exceeded": (
                    budget_ratio is not None and budget_ratio > LENGTH_BUDGET_MAX_RATIO
                ),
                "ref_protein_identity_pct": val.get("identity_pct"),
                "ref_protein_coverage_pct": val.get("coverage_pct"),
                # The same measure for the input annotation, always recorded and
                # not only when the gate refuses: it is what makes it auditable why
                # an accepted candidate is better than what it replaced.
                "annotated_protein_identity_pct": ann_identity_pct,
                "annotated_protein_coverage_pct": ann_coverage_pct,
                "annotated_terminal_stop": (
                    None if ann_prot is None else ("yes" if ann_prot.endswith("*") else "no")
                ),
                "worse_by_reference": worse_by_reference,
                "drops_terminal_stop": drops_terminal_stop,
                "candidate_incomplete_stop": incomplete,
                # Taken from the assembly, not voted by the reads: see _full_stop_after.
                "candidate_stop_from_assembly": stop,
                "worse_than_annotation": worse_than_annotation,
                **({"invalid_ends": invalid_ends} if invalid_ends else {}),
                **({} if read_support is None else {"read_support": read_support}),
                **rna_ctx,
                **({"source": "reads_recovery"} if no_internal_stop else {}),
                **pident_info,
                **_approval_note(mode, action, approved),
                **({"neighbour_regression": regression} if regression else {}),
            },
            candidate={
                "candidate_id": cand_id,
                "sequence_nt": best_seq if _will_write else None,
                "length_nt": len(best_seq),
                "length_aa": len(val["aa_seq"].rstrip("*")),
                "internal_stops": stops_aft,
                "terminal_stop": ("yes" if val["terminal_stop"]
                                  else f"incomplete ({incomplete})" if incomplete else "no"),
                "fasta_path": str(cand_fa) if cand_fa else None,
            },
        )
        _append_audit(audit_log, entry)
        audit_entries.append(entry)

        summary_rows.append({
            "gene": gene, "problem": prob_type, "action": action,
            "stops_before": stops_bef, "stops_after": stops_aft,
            "n_fraction": round(n_frac, 4), "length_nt": len(best_seq),
            "candidate_id": cand_id,
        })

    # Each problem goes through the reads first. Where that leaves no candidate
    # (anything but SUGGEST / APPLIED / NOT_SELECTED), and consensus_candidate asks
    # for it, the racon consensus of the whole molecule is tried through the same
    # steps and the same gates. Genes the detector flagged have no reads attempt.
    racon_tried: set[str] = set()
    for p in problems:
        primary = None
        if not p.get("racon_only"):
            _repair_one(p, None, audit_log, audit_entries)
            primary = audit_entries[-1]["action"]
        if racon_seq is None or primary in _CANDIDATE_BUILT or p["gene"] in racon_tried:
            continue
        racon_tried.add(p["gene"])
        built: list[dict] = []
        _repair_one(p, racon_seq, Path(os.devnull), built)
        for e in built:
            e["evidence"].update({
                "candidate_source": "racon_consensus",
                "primary_action": primary,
                "detected_by_consensus": bool(p.get("racon_only")),
                "consensus_detect_margin_nt": consensus_margin if p.get("racon_only") else None,
                "racon_commands": racon_cmds,
                "racon_backbone_cut": racon_cut,
            })
            _append_audit(audit_log, e)
            audit_entries.append(e)
    racon_bam.unlink(missing_ok=True)
    Path(str(racon_bam) + ".bai").unlink(missing_ok=True)

    # Genes that left the loop early (skipped, refused before the splice) are this
    # run's genes too: report._last_run_entries reads the run's genes from this file.
    full = {r["gene"]: r for r in summary_rows}
    summary_rows = [
        full.get(e["gene"]) or {
            "gene": e["gene"], "problem": e["problem"], "action": e["action"],
            "stops_before": e["evidence"].get("stop_codons_before"),
            "stops_after": e["evidence"].get("stop_codons_after"),
            "n_fraction": e["evidence"].get("consensus_n_fraction"),
            "length_nt": (e.get("candidate") or {}).get("length_nt"),
            "candidate_id": (e.get("candidate") or {}).get("candidate_id"),
        }
        for e in {e["gene"]: e for e in audit_entries if e["gene"] != "(molecule)"}.values()
    ]

    if reads_paths:
        t_entries, t_rows = _terminal_stop_check(
            record, reads_paths, preset, min_mq, min_depth, maj_freq, genetic_code,
            step_dir, threads, mode, selected_genes, versions, circular, approved,
            molecule_cmds)
        for e in t_entries:
            _append_audit(audit_log, e)
        audit_entries.extend(t_entries)
        summary_rows.extend(t_rows)

    # A gene the reads check reported, or still waiting on a candidate (suggest), is
    # left to that entry: its end is not settled yet.
    open_genes = {e["gene"] for e in audit_entries
                  if e["problem"] == "TERMINAL_STOP_READS" or e["action"] == "SUGGEST"}
    s_entries, s_rows = _truncated_stop_check(
        record, genetic_code, mode, selected_genes, versions, open_genes, approved)
    for e in s_entries:
        _append_audit(audit_log, e)
    audit_entries.extend(s_entries)
    summary_rows.extend(s_rows)

    applied_entry = _applied_cds_check(record, genetic_code, versions)
    if applied_entry is not None:
        _append_audit(audit_log, applied_entry)
        audit_entries.append(applied_entry)

    scaffold_entry = _scaffold_check(scaffold_ids, scaffold_min_id, versions)
    if scaffold_entry is not None:
        _append_audit(audit_log, scaffold_entry)
        audit_entries.append(scaffold_entry)

    # Always written, empty included: left in place, an earlier run's summary would
    # be read as this run's.
    import pandas as pd
    pd.DataFrame([{**r, "run_id": _RUN_ID} for r in summary_rows],
                 columns=_SUMMARY_COLUMNS).to_csv(step_dir / "summary.tsv", sep="\t",
                                                  index=False)

    return audit_entries


# ── Private helpers ────────────────────────────────────────────────────────────

# ── What apply may write ───────────────────────────────────────────────────────

_MODES = ("diagnose", "suggest", "apply")


def apply_approval(config: dict, mode: str) -> tuple[set[str] | None, set[str] | None]:
    """(genes apply may write, approved candidate ids); None means no restriction.

    Outside apply there is nothing to restrict. apply needs local_consensus.apply_genes
    (a list, or `all`; an empty list approves nothing) and either approved_candidates,
    the candidate ids ticked in a suggest run, or apply_without_review: true.
    """
    if mode not in _MODES:
        raise ValueError(f"local_consensus.mode must be one of {', '.join(_MODES)}, "
                         f"not {mode!r}")
    if mode != "apply":
        return None, None
    lc = safe_get(config, ["local_consensus"], {})
    genes = safe_get(lc, ["apply_genes"], None)
    if genes == "all":
        selected = None
    elif isinstance(genes, list):
        selected = {_normalize_token(str(g)) for g in genes}
    else:
        raise ValueError("local_consensus.mode: apply needs local_consensus.apply_genes: "
                         "a list of genes, or `all`")
    if safe_get(lc, ["apply_without_review"], False) is True:
        return selected, None
    approved = safe_get(lc, ["approved_candidates"], None)
    if not isinstance(approved, list):
        raise ValueError(
            "local_consensus.mode: apply needs local_consensus.approved_candidates, the "
            "candidate_id of each candidate reviewed in a suggest run (the report writes "
            "this list; summary.tsv has the ids), or apply_without_review: true")
    return selected, {str(x) for x in approved}


def _candidate_id(gene: str, strand: int, replaced: str, new: str) -> str:
    """Identity of an edit: the gene, its strand, the bases it replaces and the bases
    it writes. The prefix keeps YAML from reading an all-digit id as a number."""
    key = "\n".join([_normalize_token(gene), str(strand), replaced.upper(), new.upper()])
    return "c" + hashlib.sha256(key.encode()).hexdigest()[:16]


def _decide(mode: str, gene: str, cand_id: str, selected_genes: set[str] | None,
            approved: set[str] | None) -> str:
    """Action of a candidate that passed the gates."""
    if mode == "diagnose":
        return "DIAGNOSE_ONLY"
    if mode != "apply":
        return "SUGGEST"
    if selected_genes is not None and _normalize_token(gene) not in selected_genes:
        return "NOT_SELECTED"
    if approved is not None and cand_id not in approved:
        return "NOT_APPROVED"
    return "APPLIED"


def _approval_note(mode: str, action: str, approved: set[str] | None) -> dict:
    """What the audit log says about the review of an applied candidate."""
    if mode != "apply" or action != "APPLIED":
        return {}
    return {"approval": "waived (apply_without_review)" if approved is None
            else "candidate_id in approved_candidates"}

# ── Consensus candidate (racon) ────────────────────────────────────────────────

def _racon_version() -> str:
    if shutil.which(tool("racon")) is None:
        raise RuntimeError("local_consensus.consensus_candidate needs racon on the PATH "
                           "(bioconda: racon); install it or set consensus_candidate: off")
    r = subprocess.run([tool("racon"), "--version"], capture_output=True, text=True)
    return ((r.stdout or "") + (r.stderr or "")).strip().split()[0]


def _racon_consensus(seq: str, reads_paths: list[str], preset: str, work_dir: Path,
                     threads: int) -> tuple[str, list[str]]:
    """One round of racon over the whole molecule: minimap2 maps every read to it and
    racon -u polishes it, keeping what no read covers. The molecule is only the
    backbone, so what comes back is the same molecule with the base errors the reads
    outvote corrected — nothing is assembled and no structure is added.

    Returns the polished sequence and the two commands, for the audit log. It is
    never written into the record: it only supplies candidates, which go through
    the gates like any other."""
    if len(reads_paths) != 1:
        raise ValueError("consensus_candidate takes a single reads file "
                         f"(reads.<technology>), got {len(reads_paths)}")
    reads = reads_paths[0]
    work_dir.mkdir(parents=True, exist_ok=True)
    mol_fa = work_dir / "molecule.fa"
    mol_fa.write_text(f">molecule\n{seq}\n")
    paf = work_dir / "reads_vs_molecule.paf"
    map_cmd = [tool("minimap2"), "-t", str(threads), *preset.replace("-ax", "-x").split(),
               str(mol_fa), reads]
    with open(paf, "w") as fh:
        subprocess.run(map_cmd, check=True, stdout=fh, stderr=subprocess.DEVNULL)
    racon_cmd = [tool("racon"), "-u", "-t", str(threads), reads, str(paf), str(mol_fa)]
    out = subprocess.run(racon_cmd, check=True, capture_output=True, text=True).stdout
    paf.unlink()
    polished = "".join(l.strip() for l in out.splitlines() if not l.startswith(">")).upper()
    if not polished:
        raise RuntimeError("racon returned no sequence")
    out_fa = work_dir / "consensus.fa"
    out_fa.write_text(f">molecule_racon\n{polished}\n")
    return polished, [" ".join(map_cmd) + f" > {paf}", " ".join(racon_cmd) + f" > {out_fa}"]


def _racon_segment(region: str, mol: str, k: int = _RACON_SEGMENT_KMER) -> str:
    """The stretch of the circular molecule *mol* that corresponds to *region*, from
    the first and last k-mers of region that occur exactly once in mol. Empty when
    region has none."""
    n = len(mol)
    dbl = mol + mol[:k - 1]
    hits = []
    for i in range(len(region) - k + 1):
        w = region[i:i + k]
        p = dbl.find(w)
        if p >= 0 and dbl.find(w, p + 1) < 0:
            hits.append((i, p))
    if not hits:
        return ""
    (i0, p0), (i1, p1) = hits[0], hits[-1]
    ini = (p0 - i0) % n
    return (mol * 3)[ini:ini + (p1 - p0) % n + i0 + len(region) - i1]


def _write_racon_reads(region_fa: Path, racon_seq: str, out_fa: Path) -> int:
    """Write the racon stretch matching *region_fa* as pseudo-reads; returns how many."""
    region = str(next(SeqIO.parse(str(region_fa), "fasta")).seq).upper()
    seg = _racon_segment(region, racon_seq)
    if not seg:
        out_fa.write_text("")
        return 0
    out_fa.write_text("".join(f">racon{i}\n{seg}\n" for i in range(_RACON_PSEUDO_READS)))
    return _RACON_PSEUDO_READS


def _consensus_diff_problems(record, racon_seq: str, margin: int, genetic_code: int,
                             circular: bool, skip: set[str], ref_proteins: dict) -> list[dict]:
    """The annotated CDS whose sequence, ±margin nt, is not in the racon consensus.
    A gene in *skip* (already a problem) or without a reference protein is left out.
    Each comes back as a problem with problem_reason CONSENSUS_DIFF and racon_only,
    so it gets no attempt from the reads: nothing flagged it."""
    seq = str(record.seq).upper()
    hay = racon_seq + racon_seq if circular else racon_seq
    out = []
    for feat in record.features:
        if feat.type != "CDS" or len(feat.location.parts) > 1:
            continue
        raw = feat.qualifiers.get("gene", feat.qualifiers.get("product", [None]))[0]
        if raw is None:
            continue
        gene = _normalize_token(raw)
        if gene in skip or gene not in ref_proteins:
            continue
        s0, e0 = int(feat.location.start), int(feat.location.end)
        if seq[max(0, s0 - margin):e0 + margin] in hay:
            continue
        cds = coding_nt(feat, record.seq)
        aa = str(Seq(cds[:len(cds) // 3 * 3]).translate(table=genetic_code))
        out.append({"gene": gene, "start": s0 + 1, "end": e0,
                    "strand": "+" if feat.location.strand == 1 else "-",
                    "internal_stop_count": aa[:-1].count("*"),
                    "problem_reason": "CONSENSUS_DIFF", "racon_only": True})
    return out


def _map_to_molecule(reads_paths: list[str], preset: str, mol_fa: Path, bam_path: Path,
                     threads: int) -> list[str]:
    """Every read aligned to the whole molecule, sorted and indexed. Supplementary
    alignments stay: a read crossing the end of the linear sequence is split there."""
    map_cmd = run_pipeline(
        [tool("minimap2"), "-t", threads, *preset.split(), "--secondary=no", "--sam-hit-only",
         mol_fa, *reads_paths],
        [tool("samtools"), "sort", "-@", threads, "-o", bam_path])
    idx_cmd = run_pipeline([tool("samtools"), "index", bam_path])
    return [map_cmd, idx_cmd]


def _difference_sites(a: str, b: str) -> list[tuple[int, int, int, int]]:
    """(a0, a1, b0, b1): the windows of *a* and *b* around each cluster of differences."""
    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score, aligner.mismatch_score = 2, -3
    aligner.open_gap_score, aligner.extend_gap_score = -5, -1
    coords = aligner.align(a, b)[0].coordinates
    diffs = []
    for k in range(coords.shape[1] - 1):
        a0, b0 = int(coords[0, k]), int(coords[1, k])
        a1, b1 = int(coords[0, k + 1]), int(coords[1, k + 1])
        if a1 - a0 == b1 - b0:
            diffs += [(a0 + i, a0 + i + 1, b0 + i, b0 + i + 1)
                      for i in range(a1 - a0) if a[a0 + i] != b[b0 + i]]
        else:
            diffs.append((a0, a1, b0, b1))
    sites: list[tuple[int, int, int, int]] = []
    for d in diffs:
        if sites and d[0] - sites[-1][1] <= _SITE_GAP_NT:
            sites[-1] = (sites[-1][0], d[1], sites[-1][2], d[3])
        else:
            sites.append(d)
    return [(max(0, a0 - _SITE_PAD_NT), min(len(a), a1 + _SITE_PAD_NT),
             max(0, b0 - _SITE_PAD_NT), min(len(b), b1 + _SITE_PAD_NT))
            for a0, a1, b0, b1 in sites]


def _infix_distance(query: str, text: str) -> int:
    """Fewest edits between *query* and any substring of *text* (Myers bit-parallel)."""
    m = len(query)
    peq: dict[str, int] = {}
    for i, c in enumerate(query):
        peq[c] = peq.get(c, 0) | 1 << i
    full, last = (1 << m) - 1, 1 << (m - 1)
    pv, mv, score, best = full, 0, m, m
    for c in text:
        eq = peq.get(c, 0)
        xv = eq | mv
        xh = (((eq & pv) + pv) ^ pv) | eq
        ph = mv | (~(xh | pv) & full)
        mh = pv & xh
        if ph & last:
            score += 1
        elif mh & last:
            score -= 1
        ph = (ph << 1) & full
        mh = (mh << 1) & full
        pv = mh | (~(xv | ph) & full)
        mv = ph & xv
        best = min(best, score)
    return best


def _read_stretches(bam_path: Path, w0: int, w1: int, mol_len: int,
                    min_mq: int = 0) -> list[str]:
    """The sequence of each read over [w0, w1) of the molecule, plus the slack, for up
    to _SITE_MAX_READS of the reads mapped with min_mq or better that go beyond the
    window on both sides, one alignment per read."""
    lo, hi = max(0, w0 - _SITE_SPAN_NT), min(mol_len, w1 + _SITE_SPAN_NT)
    with pysam.AlignmentFile(str(bam_path), "rb") as bam:
        covering = list({
            (r.query_name, r.is_read2): r for r in bam.fetch("molecule", w0, w1)
            if r.mapping_quality >= min_mq
            and r.reference_start <= lo and r.reference_end >= hi}.values())
    if len(covering) > _SITE_MAX_READS:
        covering = random.Random(1).sample(covering, _SITE_MAX_READS)
    stretches = []
    for read in covering:
        q0 = q1 = None
        for qpos, rpos in read.get_aligned_pairs(matches_only=True):
            if q0 is None and rpos >= w0 - _SITE_SLACK_NT:
                q0 = qpos
            if rpos >= w1 + _SITE_SLACK_NT:
                q1 = qpos
                break
        stretches.append(read.query_sequence[q0:q1].upper())
    return stretches


def _read_support(bam_path: Path, mol: str, start0: int, end0: int, new: str,
                  min_mq: int = 0) -> list[dict]:
    """How the reads vote on putting *new* (forward strand) over mol[start0:end0].

    The stretch with its flanks, as it is and as the splice would leave it, are
    aligned; at each site where they differ, each covering read counts for the one it
    is closer to by edit distance (a tie counts for neither). One dict per site, with
    its window on *mol*; none when the two are the same."""
    left = mol[max(0, start0 - _SITE_FLANK_NT):start0]
    right = mol[end0:end0 + _SITE_FLANK_NT]
    old, cand = left + mol[start0:end0] + right, left + new + right
    offset = start0 - len(left)
    support = []
    for a0, a1, b0, b1 in _difference_sites(old, cand):
        stretches = _read_stretches(bam_path, offset + a0, offset + a1, len(mol), min_mq)
        votes = Counter()
        for seq in stretches:
            d_old, d_new = _infix_distance(old[a0:a1], seq), _infix_distance(cand[b0:b1], seq)
            votes["input" if d_old < d_new else "candidate" if d_new < d_old else "tie"] += 1
        support.append({"start": offset + a0, "end": offset + a1, "reads": len(stretches),
                        "reads_for_candidate": votes["candidate"],
                        "reads_for_input": votes["input"]})
    return support


def _resolve_reads(reads_cfg: dict) -> list[str]:
    """The read files of reads.<technology>; none configured gives an empty list.

    A configured file that is missing is an error: dropped in silence, a run went on
    with one mate, or without the reads at all. So is a file of another technology,
    which would be mapped with the preset of this one.
    """
    technology = safe_get(reads_cfg, ["technology"], "hifi")
    if technology not in _MINIMAP2_PRESETS:
        raise ValueError(f"reads.technology must be one of {', '.join(_MINIMAP2_PRESETS)}, "
                         f"not {technology!r}")
    keys = (("illumina_r1", "illumina_r2") if technology == "illumina" else (technology,))
    extra = [k for k in ("hifi", "ont", "clr", "illumina_r1", "illumina_r2")
             if k not in keys and reads_cfg.get(k)]
    if extra:
        raise ValueError(
            f"reads.technology is {technology}, but reads.{', reads.'.join(extra)} "
            f"is also set; reads of more than one technology are not supported")
    paths: list[str] = []
    for key in keys:
        v = reads_cfg.get(key)
        if not v:
            continue
        for p in (v if isinstance(v, list) else [v]):
            if not Path(str(p)).is_file():
                raise FileNotFoundError(f"reads.{key}: no such file: {p}")
            paths.append(str(p))
    return paths


def _proteins_from_record(rec, genetic_code: int, own_table: bool = False) -> dict[str, str]:
    """Protein of each annotated CDS in the record, by normalised gene name.

    own_table: translate with the CDS's /transl_table (a reference record), not
    with genetic_code, which stays the fallback."""
    proteins: dict[str, str] = {}
    for feat in rec.features:
        if feat.type != "CDS":
            continue
        raw = feat.qualifiers.get("gene", feat.qualifiers.get("product", [None]))[0]
        if raw is None:
            continue
        gene = _normalize_token(raw)
        try:
            aa = str(Seq(coding_nt(feat, rec.seq)).translate(
                table=cds_table(feat, genetic_code) if own_table else genetic_code,
                to_stop=False))
        except Exception:
            continue
        proteins[gene] = aa
    return proteins


def _load_ref_proteins(ref_gb: Path, genetic_code: int) -> dict[str, str]:
    proteins: dict[str, str] = {}
    if not ref_gb.exists():
        return proteins
    for rec in SeqIO.parse(str(ref_gb), "genbank"):
        proteins.update(_proteins_from_record(rec, genetic_code, own_table=True))
    return proteins


def _rna_neighbours(record, g0: int, g1: int):
    """RNA features flanking the span [g0, g1), and the ones the span contains.

    A feature lying entirely inside the span comes back apart, as nested, and
    never as a neighbour: it is a prediction inside a CDS, and the CDS is what
    the reference protein hits. In the stingless bee contig two of them exist —
    tRNA-Glu inside CYTB (70 nt) and tRNA-Trp inside COX1 (54 nt), both absent
    from the manual curation. Treating those two as a limit would cut CYTB from
    1143 to 1073 nt and break the gene the curation already settled.

    Returns (upstream, downstream, nested), each (start0, end0, name). An RNA
    across the origin counts by its parts; whole, it spans the molecule.
    """
    rnas = [(int(p.start), int(p.end), feature_name(f))
            for f in record.features if f.type in _RNA_TYPES
            for p in f.location.parts]
    nested  = [(s, e, n) for s, e, n in rnas if s >= g0 and e <= g1]
    outside = [(s, e, n) for s, e, n in rnas if not (s >= g0 and e <= g1)]
    up = max((x for x in outside if x[0] < g0), key=lambda x: x[0], default=None)
    dn = min((x for x in outside if x[1] > g1), key=lambda x: x[0], default=None)
    return up, dn, nested


def _other_cds_in_span(record, gene: str, g0: int, g1: int):
    """The annotated CDS of another gene that the span [g0, g1) covers most.

    Returns (name, overlap_nt), or None when no other gene's CDS is touched. See
    OTHER_CDS_MAX_FRACTION. Counted part by part: the start and end of a CDS
    across the origin span the whole molecule.
    """
    best = None
    for f in record.features:
        if f.type != "CDS" or _normalize_token(feature_name(f)) == _normalize_token(gene):
            continue
        ov = sum(max(0, min(g1, int(p.end)) - max(g0, int(p.start)))
                 for p in f.location.parts)
        if ov > 0 and (best is None or ov > best[1]):
            best = (feature_name(f), ov)
    return best


def _snap_out_of_rna(record, start0: int, end0: int, cand_len: int) -> tuple[int, int, int]:
    """Slide the repair window so it stops reaching into a flanking RNA feature.

    The window is two spans at once: [start0, end0), which the splice excises,
    and [start0, start0 + cand_len), the gene left in its place. Whichever
    reaches further into the neighbour sets the slide, and both move together —
    the candidate's sequence comes from the reads and does not change, only where
    it lands. Sliding by less than flank_bp keeps it inside the region the reads
    were mapped to, so the consensus behind the candidate still holds.

    Only an RNA feature outside the gene counts (see _rna_neighbours). The slide
    is refused — returning the coordinates untouched, with the conflict left in
    the audit log for the curator — when both ends are invaded, when it would
    carry the window into the opposite neighbour, or when it would run off the
    molecule: there is then no placement that satisfies both ends, and guessing
    one is worse than reporting it.

    In the stingless bee run this moves nothing: measured with and against it, the
    molecule and its annotation come out byte for byte identical and every gene
    records a snap of 0. The conflict it answers was real in an earlier state of
    this code -- ND3 anchored at 340..686, ending 12 nt inside tRNA-Gly, 7 of them
    rewritten by the splice -- and the commits of this series settled it by
    anchoring ND3 at 328..673 instead. So this is a guard, and its cost is that it
    trusts an RNA prediction whenever that prediction is not wholly inside the
    gene: a tRNA predicted 10 nt into a real CDS is not nested, and the gene would
    slide to accommodate it. Check rna_boundary_snap_nt before accepting a
    molecule it moved.

    Returns (start0, end0, shift); shift is 0 when nothing moved.
    """
    up, dn, _ = _rna_neighbours(record, start0, start0 + cand_len)
    right = max(end0, start0 + cand_len)
    over5 = (up[1] - start0) if up else 0
    over3 = (right - dn[0]) if dn else 0
    if over5 > 0 and over3 > 0:
        return start0, end0, 0
    shift = over5 if over5 > 0 else (-over3 if over3 > 0 else 0)
    if shift == 0:
        return start0, end0, 0

    new_s0, new_e0 = start0 + shift, end0 + shift
    if new_s0 < 0 or max(new_e0, new_s0 + cand_len) > len(record.seq):
        return start0, end0, 0
    if up and new_s0 < up[1]:
        return start0, end0, 0
    if dn and max(new_e0, new_s0 + cand_len) > dn[0]:
        return start0, end0, 0
    return new_s0, new_e0, shift


def _full_stop_after(record, start0: int, end0: int, strand: int,
                     genetic_code: int) -> str | None:
    """The stop codon right after the window's 3' end, in the gene's direction.

    None when those three bases are not a stop of the genetic code, or when they
    run into an RNA on the gene's strand with nothing before it but T or TA (or
    nothing at all): a CDS does not run through a tRNA (fish COX2, whose TAA sat
    14 nt inside tRNA-Lys) — that case is the T/TA of _incomplete_stop_to_rna,
    not this. A stop that starts before the RNA otherwise is the gene's, and so
    is one over an RNA on the other strand: V. berus ND4 AGG and A. platyrhynchos
    ND1 AGG run 1 and 2 nt into tRNA-His/-Ile, COX1 AGA/AGG 9–10 nt into tRNA-Ser
    on the other strand, in the RefSeq and in the truth alike. An RNA across the
    origin is checked by its parts: as a whole it spans the molecule and refused
    every stop (HiFi/ONT grid, 2026-11-25).
    """
    s, e = (end0, end0 + 3) if strand == 1 else (start0 - 3, start0)
    if s < 0 or e > len(record.seq):
        return None
    codon = record.seq[s:e]
    codon = str(codon if strand == 1 else codon.reverse_complement()).upper()
    if not _is_stop(codon, genetic_code) \
            or _bases_before_rna(record, s, e, strand, codon) is not None:
        return None
    return codon


def _bases_before_rna(record, s: int, e: int, strand: int, codon: str) -> int | None:
    """How much of the stop codon at [s, e) precedes an RNA on the gene's strand,
    when that is nothing, T or TA; otherwise None. See _full_stop_after.
    """
    for f in record.features:
        if f.type not in _RNA_TYPES or f.location.strand != strand:
            continue
        for p in f.location.parts:
            if int(p.start) < e and int(p.end) > s:
                before = (max(0, int(p.start) - s) if strand == 1
                          else max(0, e - int(p.end)))
                if codon[:before] in ("",) + PARTIAL_STOPS:
                    return before
    return None


def _incomplete_stop_to_rna(record, start0: int, end0: int, strand: int) -> str | None:
    """T or TA left in the assembly between the window's 3' end and the next RNA.

    Read in the gene's direction: after end0 on the plus strand, before start0
    (reverse complemented) on the minus strand. Only what fills the gap to the
    RNA exactly counts — one base short or long and it is not this.
    """
    up, dn, _ = _rna_neighbours(record, start0, end0)
    for p in PARTIAL_STOPS:
        n = len(p)
        if strand == 1 and dn is not None and dn[0] == end0 + n \
                and str(record.seq[end0:end0 + n]).upper() == p:
            return p
        if strand == -1 and up is not None and up[1] == start0 - n \
                and str(record.seq[start0 - n:start0].reverse_complement()).upper() == p:
            return p
    return None


def _reads_over_window(bam_path: Path, contig: str, w0: int, w1: int, min_mq: int):
    """Each primary read's own sequence over [w0, w1), insertions included.

    Only reads aligned on both sides of the window (w0 - 1 and w1 matched) count,
    so a read that starts or stops inside it does not vote. Returns a Counter of
    sequence -> number of reads, and sequence -> set of strands.
    """
    counts, strands = Counter(), {}
    with pysam.AlignmentFile(str(bam_path), "rb") as bam:
        for a in bam.fetch(contig, max(0, w0 - 1), w1 + 1):
            if a.is_secondary or a.is_supplementary or a.mapping_quality < min_mq:
                continue
            q = {r: qp for qp, r in a.get_aligned_pairs(matches_only=True)}
            if (w0 - 1) not in q or w1 not in q:
                continue
            s = a.query_sequence[q[w0 - 1] + 1:q[w1]].upper()
            counts[s] += 1
            strands.setdefault(s, set()).add(a.is_reverse)
    return counts, strands


def _window_cds(seq: str, cds_s0: int, cds_e0: int, strand: int, w0: int, w1: int,
                reads_seq: str, genetic_code: int):
    """The gene as one read's sequence over [w0, w1) gives it, or None.

    Returns (new_cds, e): the CDS from its start to the first in-frame stop, in gene
    orientation, and how many bases of reads_seq (gene orientation) reach up to the
    end of that stop — only when the stop ends inside the window.
    """
    delta = len(reads_seq) - (w1 - w0)
    new_mol = seq[:w0] + reads_seq + seq[w1:]
    if strand == 1:
        ori, start = new_mol, cds_s0
        win0, win1 = w0, w0 + len(reads_seq)
    else:
        ori = str(Seq(new_mol).reverse_complement())
        start = len(new_mol) - (cds_e0 + delta)
        win0, win1 = len(new_mol) - (w0 + len(reads_seq)), len(new_mol) - w0
    for i in range(start, len(ori) - 2, 3):
        if _is_stop(ori[i:i + 3], genetic_code):
            if not (win0 < i + 3 <= win1):
                return None
            return ori[start:i + 3], i + 3 - win0
    return None


def _terminal_fix(seq: str, cds_s0: int, cds_e0: int, strand: int, w0: int, w1: int,
                  reads_seq: str, genetic_code: int):
    """The CDS that the reads' sequence over [w0, w1) gives, or None.

    seq is the molecule (plus strand). Returns (span_s0, span_e0, new_cds) — the
    stretch of the molecule the new CDS replaces and the CDS in gene orientation —
    only when the gene reads from its start to its first stop with that stop inside
    the window, and every base past the stop is the assembly's.
    """
    got = _window_cds(seq, cds_s0, cds_e0, strand, w0, w1, reads_seq, genetic_code)
    if got is None:
        return None
    new_cds, e = got
    asm = seq[w0:w1]
    delta = len(reads_seq) - len(asm)
    if strand == 1:
        if reads_seq[e:] != asm[e - delta:]:
            return None
        return cds_s0, w0 + e - delta, new_cds
    keep = len(reads_seq) - e  # bases left of the stop on the plus strand
    if reads_seq[:keep] != asm[:keep]:
        return None
    return w0 + keep, cds_e0, new_cds


def _terminal_vote(seq: str, cds_s0: int, cds_e0: int, strand: int, w0: int, w1: int,
                   counts, genetic_code: int, maj_freq: float):
    """The reads' vote on a gene's end: (fix, reads_seq, n_seq, n_cds) or None.

    Each read votes for the CDS its sequence over the window gives (up to the first
    stop), so what lies past the stop does not split the vote: B. terrestris ND5
    ends in TAA followed by (TA)n, whose length varies among the reads (-3 to +7 nt
    over 350 reads) and left no window sequence above 34%. The winning CDS needs
    maj_freq of the reads; the edit is then the commonest sequence among its
    voters that leaves every base past the stop as the assembly has it.
    """
    depth = sum(counts.values())
    by_cds = Counter()
    for s, c in counts.items():
        got = _window_cds(seq, cds_s0, cds_e0, strand, w0, w1, s, genetic_code)
        by_cds[got[0] if got else None] += c
    cds_top, n_cds = by_cds.most_common(1)[0]
    if cds_top is None or n_cds / depth < maj_freq:
        return None
    for s, c in counts.most_common():
        got = _window_cds(seq, cds_s0, cds_e0, strand, w0, w1, s, genetic_code)
        if got and got[0] == cds_top:
            fix = _terminal_fix(seq, cds_s0, cds_e0, strand, w0, w1, s, genetic_code)
            if fix is not None:
                return fix, s, c, n_cds
    return None


def _cut_outside_cds(record) -> int:
    """Middle of the longest stretch no CDS covers, the circle's wrap included."""
    n = len(record.seq)
    # Part by part: the start and end of a CDS across the origin span the molecule.
    cov = sorted((int(p.start), int(p.end))
                 for f in record.features if f.type == "CDS" for p in f.location.parts)
    if not cov:
        return 0
    best, cut, reach = -1, 0, cov[0][1]
    for (s, e) in cov[1:]:
        if s - reach > best:
            best, cut = s - reach, (reach + s) // 2
        reach = max(reach, e)
    wrap = cov[0][0] + n - reach
    if wrap > best:
        cut = (reach + wrap // 2) % n
    return cut


# _start_past_upstream_stop: how many codons the new start may leave unaccounted for,
# between the reference residues that precede the tblastn hit and the codons from the
# new start to the hit. A real early start leaves few (A. mellifera ND4 on E1: 7-8,
# a divergent N-terminus); a frameshift upstream of the stop leaves the whole stretch
# it put out of frame (36-121 on E1: Bombus CYTB, Nematostella ATP6), and the reads
# cannot see it, since the bases from the stop to the new start are right.
START_SHIFT_MAX_DEFICIT_CODONS = 15


def _start_past_upstream_stop(seq: str, s0: int, e0: int, strand: int, tblastn_tsv: Path,
                              genetic_code: int):
    """A start for a CDS whose only internal stops lie before the reference protein.

    The annotator can start a gene a few codons early, on a start codon upstream of
    a real stop: MitoFinder puts A. mellifera ND4 nine codons before its ATG, with a
    TAA (95% of the reads) at codon 6, in every annotation of the E1 benchmark,
    control included. The gene then has one internal stop that no read repair can
    remove, and the 3' check (_window_cds) stops at it. When every internal stop
    ends before the codon where the best tblastn hit of the reference protein
    begins, in its frame, the gene starts at the first start codon of the genetic
    code after the last of them, provided that codon is not past the hit's start and
    the codons from it to the hit hold all but START_SHIFT_MAX_DEFICIT_CODONS of the
    reference residues before the hit.

    Returns (new_s0, new_e0, stop_i, start_i, w0, w1) — stop_i and start_i offsets
    into the old CDS in gene orientation, [w0, w1) the molecule's stretch from the
    stop to the new start codon, for the reads to confirm — or None.
    """
    best = None
    for line in open(tblastn_tsv):
        parts = line.rstrip("\n").split("\t")
        if len(parts) >= 12 and (best is None or float(parts[11]) > best[0]):
            best = (float(parts[11]), int(parts[8]), int(parts[9]), int(parts[6]))
    if best is None or (best[2] > best[1]) != (strand == 1):
        return None
    hit0 = (best[1] - 1 - s0) if strand == 1 else (e0 - best[1])
    cds = seq[s0:e0] if strand == 1 else str(Seq(seq[s0:e0]).reverse_complement())
    if hit0 <= 0 or hit0 % 3 or hit0 >= len(cds):
        return None
    stops = [i for i in range(0, len(cds) - 3, 3) if _is_stop(cds[i:i + 3], genetic_code)]
    if not stops or stops[-1] + 3 > hit0:
        return None
    starts = CodonTable.unambiguous_dna_by_id[genetic_code].start_codons
    start_i = next((i for i in range(stops[-1] + 3, hit0 + 1, 3)
                    if cds[i:i + 3] in starts), None)
    if start_i is None or (best[3] - 1) - (hit0 - start_i) // 3 > START_SHIFT_MAX_DEFICIT_CODONS:
        return None
    if strand == 1:
        return s0 + start_i, e0, stops[-1], start_i, s0 + stops[-1], s0 + start_i + 3
    return s0, e0 - start_i, stops[-1], start_i, e0 - start_i - 3, e0 - stops[-1]


def _move_cds_start(record, gene: str, s0: int, e0: int, new_s0: int, new_e0: int) -> None:
    """Give the gene's CDS feature at [s0, e0) the span [new_s0, new_e0)."""
    target = _normalize_token(gene)
    for f in record.features:
        if f.type == "CDS" and int(f.location.start) == s0 and int(f.location.end) == e0 \
                and _normalize_token(f.qualifiers.get("gene", [feature_name(f)])[0]) == target:
            f.location = FeatureLocation(new_s0, new_e0, strand=f.location.strand)


def _map_molecule(full: str, cut: int, reads_paths, preset, min_mq, step_dir, threads,
                  versions) -> tuple[Path, list[str]]:
    """The reads on the whole molecule cut at *cut*: (BAM, commands run). The BAM is
    reused while the molecule and the reads are the same (see _map_region)."""
    out_dir = step_dir / "terminal_stop"
    out_dir.mkdir(exist_ok=True)
    fa, bam = out_dir / "molecule.fa", out_dir / "mapped.filtered.bam"
    fa.write_text(f">molecule\n{full[cut:] + full[:cut]}\n")
    return bam, _map_region(reads_paths, preset, fa, bam, threads, min_mq, versions)


def _terminal_stop_check(record, reads_paths, preset, min_mq, min_depth, maj_freq,
                         genetic_code, step_dir, threads, mode, selected_genes,
                         versions, circular,
                         approved: set[str] | None = None,
                         earlier_cmds: list[str] | None = None,
                         ) -> tuple[list[dict], list[dict]]:
    """Check the 3' end of every CDS against the reads; see TERMINAL_WINDOW_IN_NT.

    Runs on the molecule as the repairs left it. Logs an entry only where the reads'
    majority differs from the assembly at a gene's end by an indel that gives the
    gene a complete stop; in apply mode it is written. Returns (entries, summary rows).

    Only an indel counts. A lost base is what this looks for; a substitution at a
    gene's end is the sample's own variation — B. terrestris ND4L, three
    substitutions carried by 72% of the reads and not by the rest, in a control run
    with no error to repair.

    On a circular molecule the reads are mapped to a copy cut in the longest
    stretch without CDS, so no gene's window touches the ends: rotation to COX1
    puts a minus-strand COX1's stop at position 0 (B. terrestris), where the window
    would run off a linear copy and reads across the origin would not map.
    """
    contig = "molecule"
    full = str(record.seq).upper()
    n = len(full)
    cut = _cut_outside_cds(record) if circular else 0
    seq = full[cut:] + full[:cut]  # coordinate x here is (x + cut) % n in the record
    bam, cmds = _map_molecule(full, cut, reads_paths, preset, min_mq, step_dir, threads,
                              versions)
    cmds = cmds or earlier_cmds or []  # none run: the mapping of the two-base scan

    cds = [f for f in record.features if f.type == "CDS" and len(f.location.parts) == 1]
    fixes, skipped = [], []
    for f in cds:
        gene, strand = feature_name(f), f.location.strand or 1
        s0 = (int(f.location.start) - cut) % n
        e0 = s0 + int(f.location.end) - int(f.location.start)
        if strand == 1:
            w0, w1 = e0 - TERMINAL_WINDOW_IN_NT, e0 + TERMINAL_WINDOW_OUT_NT
        else:
            w0, w1 = s0 - TERMINAL_WINDOW_OUT_NT, s0 + TERMINAL_WINDOW_IN_NT
        if w0 < 1 or w1 >= n or w1 - w0 > e0 - s0:
            continue
        counts, strands = _reads_over_window(bam, contig, w0, w1, min_mq)
        depth = sum(counts.values())
        if depth < min_depth:
            continue
        vote = _terminal_vote(seq, s0, e0, strand, w0, w1, counts, genetic_code, maj_freq)
        if vote is None:
            continue
        fix, top, n_top, n_cds = vote
        asm = seq[w0:w1]
        old_cds = str(f.extract(record.seq)).upper()
        # top keeps every base past the stop, so its length change lies before it.
        if len(top) == len(asm) or len(strands[top]) < 2 or fix[2] == old_cds \
                or abs(len(top) - len(asm)) > TERMINAL_MAX_DELTA_NT:
            continue
        span_s0 = (fix[0] + cut) % n
        span_e0 = span_s0 + fix[1] - fix[0]
        if span_e0 > n:  # the edit itself straddles the record's origin
            skipped.append(gene)
            continue
        fixes.append((f, gene, strand, (w0 + cut) % n, asm, top, n_top, n_cds, depth,
                      (span_s0, span_e0, fix[2]), old_cds))

    entries, rows = [], []
    for gene in skipped:
        entries.append(_make_entry(gene, "TERMINAL_STOP_READS", "SKIPPED_ACROSS_ORIGIN",
                                   versions, cmds, 0, 0,
                                   evidence_extra={"type": "reads_majority_3prime_window"}))
    # Downstream first, as in the main loop, so each fix's coordinates still hold.
    for (f, gene, strand, w0, asm, top, n_top, n_cds, depth, fix, old_cds) \
            in sorted(fixes, key=lambda x: x[9][0], reverse=True):
        w1 = w0 + len(asm)
        span_s0, span_e0, new_cds = fix
        cand_id = _candidate_id(gene, strand, old_cds, new_cds)
        action = _decide(mode, gene, cand_id, selected_genes, approved)
        regression = _neighbour_regression(record, gene, span_s0, span_e0, strand,
                                           new_cds, genetic_code)
        if regression and action == "APPLIED":
            action = "REJECTED_BREAKS_NEIGHBOUR"
        if action == "APPLIED":
            _apply_to_record(record, gene, span_s0, span_e0, strand, new_cds,
                             genetic_code)
        entry = _make_entry(gene, "TERMINAL_STOP_READS", action, versions, cmds, 0, 0,
                            evidence_extra={
                                "type": "reads_majority_3prime_window",
                                "window": f"{record.id}:{w0}-{w1}",
                                "assembly_window": asm,
                                "reads_window": top,
                                "reads_supporting": n_top,
                                "reads_supporting_cds": n_cds,
                                "reads_spanning": depth,
                                "length_delta_nt": len(top) - len(asm),
                                "old_cds_end": old_cds[-6:],
                                "old_length_nt": len(old_cds),
                                "splice_coords": f"{record.id}:{span_s0}-{span_e0}:"
                                                 f"{'+' if strand == 1 else '-'}",
                                **_approval_note(mode, action, approved),
                                **({"neighbour_regression": regression}
                                   if regression else {}),
                            },
                            candidate={"candidate_id": cand_id,
                                       "sequence_nt": new_cds, "length_nt": len(new_cds),
                                       "length_aa": len(new_cds) // 3 - 1,
                                       "internal_stops": 0, "terminal_stop": "yes",
                                       "fasta_path": None})
        entries.append(entry)
        rows.append({"gene": gene, "problem": "TERMINAL_STOP_READS", "action": action,
                     "stops_before": 0, "stops_after": 0, "n_fraction": 0.0,
                     "length_nt": len(new_cds), "candidate_id": cand_id})
    return entries, rows


def _truncated_stop_check(record, genetic_code: int, mode: str, selected_genes,
                          versions: dict, open_genes: set[str],
                          approved: set[str] | None = None
                          ) -> tuple[list[dict], list[dict]]:
    """Annotate the truncated stop of a CDS that has none: T or TA before an RNA.

    A CDS annotated up to its last sense codon, with only T or TA between it and
    the next RNA, ends in those bases, completed by polyadenylation — the rule
    _incomplete_stop_to_rna gives a candidate, here for the CDS no repair touched,
    since a missing stop triggers nothing. Annotation only: no base changes.

    Left alone: a CDS with any stop or a length that is not a multiple of three, a
    complete stop right after it (_full_stop_after), a 3' end declared partial, a
    feature across the origin and a gene in open_genes. Returns (entries, rows).
    """
    entries, rows = [], []
    for f in record.features:
        if f.type != "CDS" or len(f.location.parts) != 1 or f.location.strand not in (1, -1):
            continue
        gene, strand = feature_name(f), f.location.strand
        three = f.location.end if strand == 1 else f.location.start
        if gene in open_genes or isinstance(three, (AfterPosition, BeforePosition)):
            continue
        nt = str(f.extract(record.seq)).upper()
        cds = coding_nt(f, record.seq)
        if len(cds) % 3 or "*" in str(Seq(cds).translate(table=genetic_code)):
            continue
        s0, e0 = int(f.location.start), int(f.location.end)
        if _full_stop_after(record, s0, e0, strand, genetic_code):
            continue
        added = _incomplete_stop_to_rna(record, s0, e0, strand)
        if not added:
            continue
        new_s0, new_e0 = (s0, e0 + len(added)) if strand == 1 else (s0 - len(added), e0)
        rna = next(feature_name(r) for r in record.features if r.type in _RNA_TYPES
                   for p in r.location.parts
                   if (int(p.start) == new_e0 if strand == 1 else int(p.end) == new_s0))
        cand_id = _candidate_id(gene, strand, nt, nt + added)
        action = _decide(mode, gene, cand_id, selected_genes, approved)
        if action == "APPLIED":
            # The 5' position object stays: it may be declared partial.
            f.location = (FeatureLocation(f.location.start, new_e0, strand) if strand == 1
                          else FeatureLocation(new_s0, f.location.end, strand))
        sign = "+" if strand == 1 else "-"
        entries.append(_make_entry(
            gene, "TRUNCATED_STOP_UNANNOTATED", action, versions, [], 0, 0,
            evidence_extra={
                "type": "t_ta_flush_with_next_rna",
                "added_nt": added,
                "neighbour": rna,
                "old_coords": f"{record.id}:{s0}-{e0}:{sign}",
                "new_coords": f"{record.id}:{new_s0}-{new_e0}:{sign}",
                "old_cds_end": nt[-6:],
                "old_length_nt": len(nt),
                **_approval_note(mode, action, approved),
            },
            candidate={"candidate_id": cand_id, "sequence_nt": nt + added, "length_nt": len(nt) + len(added),
                       "length_aa": len(nt) // 3, "internal_stops": 0,
                       "terminal_stop": f"incomplete ({added})", "fasta_path": None}))
        rows.append({"gene": gene, "problem": "TRUNCATED_STOP_UNANNOTATED", "action": action,
                     "stops_before": 0, "stops_after": 0, "n_fraction": 0.0,
                     "length_nt": len(nt) + len(added), "candidate_id": cand_id})
    return entries, rows


def _rna_context(record, g0: int, g1: int) -> dict:
    """Where the repaired gene lands relative to the molecule's own RNA features.

    g0/g1 are the genomic span the splice will leave behind (start0 plus the
    candidate's length), so the gaps are what the molecule will actually show.
    """
    up, dn, nested = _rna_neighbours(record, g0, g1)
    ctx = {
        "rna_neighbour_5prime": f"{up[2]}:{up[1]}" if up else None,
        "rna_gap_5prime_nt":    (g0 - up[1]) if up else None,
        "rna_neighbour_3prime": f"{dn[2]}:{dn[0]}" if dn else None,
        "rna_gap_3prime_nt":    (dn[0] - g1) if dn else None,
        "rna_space_nt":         (dn[0] - up[1]) if (up and dn) else None,
        "rna_nested_in_gene":   ",".join(f"{n}:{e - s}" for s, e, n in nested) or None,
    }
    # Overrunning a neighbour that is not nested is the case worth reading: the
    # gene ends up on sequence another feature claims, and that feature was not
    # predicted inside it.
    ctx["rna_boundary_conflict"] = any(
        g is not None and g < 0 for g in (ctx["rna_gap_5prime_nt"], ctx["rna_gap_3prime_nt"])
    )
    return ctx


def _extract_region(seq, start0: int, end0: int, flank_bp: int,
                    out_fa: Path, gene: str) -> tuple[int, int, int, int]:
    """Extract [start0-flank, end0+flank] from seq, write FASTA.

    seq is the molecule as it arrived, never the record being edited: see the
    note at pristine_seq in repair_cds_local_consensus.

    Returns (reg_start0, reg_end0, cds_start_in_region, cds_end_in_region).
    """
    seq_len    = len(seq)
    reg_start0 = max(0, start0 - flank_bp)
    reg_end0   = min(seq_len, end0 + flank_bp)
    left_flank = start0 - reg_start0
    cds_len    = end0 - start0
    out_fa.write_text(f">region_{gene}\n{str(seq[reg_start0:reg_end0]).upper()}\n")
    return reg_start0, reg_end0, left_flank, left_flank + cds_len


def _map_region(reads_paths: list[str], preset: str, region_fa: Path, bam_path: Path,
                threads: int, min_mq: int, versions: dict) -> list[str]:
    """_map_and_filter, reusing the BAM already in bam_path when what produced it is
    unchanged: the read files (path, size, modification time), the region sequence,
    the preset, min_mq and the mapper versions. Returns the commands run, none on reuse.

    The manifest is removed before remapping and written after the index, so an
    interrupted run leaves no BAM that looks current."""
    manifest = bam_path.with_name("mapping.json")
    key = json.dumps({
        "reads": [[str(Path(p).resolve()), Path(p).stat().st_size, Path(p).stat().st_mtime_ns]
                  for p in reads_paths],
        "region_sha256": hashlib.sha256(region_fa.read_bytes()).hexdigest(),
        "preset": preset,
        "min_mq": min_mq,
        "minimap2": versions.get("minimap2"),
        "samtools": versions.get("samtools"),
    }, sort_keys=True)
    bai = Path(str(bam_path) + ".bai")
    if bam_path.exists() and bai.exists() and manifest.exists() and manifest.read_text() == key:
        return []
    manifest.unlink(missing_ok=True)
    bam_path.unlink(missing_ok=True)
    bai.unlink(missing_ok=True)
    cmds = _map_and_filter(reads_paths, preset, region_fa, bam_path, threads, min_mq)
    manifest.write_text(key)
    return cmds


def _map_and_filter(reads_paths: list[str], preset: str, region_fa: Path,
                    bam_path: Path, threads: int, min_mq: int) -> list[str]:
    raw_bam  = bam_path.with_suffix(".unsorted.bam")
    map_cmd  = run_pipeline(
        [tool("minimap2"), "-t", threads, *preset.split(), region_fa, *reads_paths],
        [tool("samtools"), "sort", "-@", threads, "-o", raw_bam])
    filt_cmd = run_pipeline([tool("samtools"), "view", "-b", "-q", min_mq, "-F", 2308,
                             raw_bam, "-o", bam_path])
    idx_cmd  = run_pipeline([tool("samtools"), "index", bam_path])
    raw_bam.unlink(missing_ok=True)
    return [map_cmd, filt_cmd, idx_cmd]


def _extract_reads_from_bam(bam_path: Path, ref_name: str, out_fa: Path) -> int:
    """Dump mapped read sequences from bam_path to out_fa FASTA.

    Paired-end mates share a QNAME, so the FASTA id carries a /1 or /2 suffix and
    deduplication keys on (name, mate). Keying on the name alone would discard one
    mate of every pair, and emitting both under the same id would collide in
    _extract_hit_regions, where read ids index the tblastn hits.

    Returns read count.
    """
    seen: set[tuple[str, int]] = set()
    count = 0
    with pysam.AlignmentFile(str(bam_path), "rb") as bam:
        with open(out_fa, "w") as fa:
            for read in bam.fetch(ref_name):
                if read.is_unmapped or read.query_sequence is None:
                    continue
                mate = 2 if read.is_read2 else 1
                if (read.query_name, mate) in seen:
                    continue
                seen.add((read.query_name, mate))
                name = f"{read.query_name}/{mate}" if read.is_paired else read.query_name
                fa.write(f">{name}\n{read.query_sequence}\n")
                count += 1
    return count


def _coverage_kept(by_read: dict, cutoff: float, min_hsp_len: int) -> float:
    """Fraction of the protein's reachable coverage that survives this cutoff.

    Numerator: length of the union of the HSPs of the reads that pass the cutoff
    and the length floor. Denominator: the same union over all reads with a hit.
    The protein length cancels out, so the ratio does not measure divergence from
    the reference — only what the cutoff discarded. See PIDENT_MIN_COVERAGE_FRAC.
    """
    def _union(sel) -> int:
        iv = sorted(sel)
        if not iv:
            return 0
        total, cur_s, cur_e = 0, iv[0][0], iv[0][1]
        for s, e in iv[1:]:
            if s <= cur_e + 1:
                cur_e = max(cur_e, e)
            else:
                total += cur_e - cur_s + 1
                cur_s, cur_e = s, e
        return total + cur_e - cur_s + 1

    all_hits = [(qs, qe) for _, _, _, qs, qe in by_read.values()]
    above_cut = [(qs, qe) for _, pid, hl, qs, qe in by_read.values()
                 if pid >= cutoff and hl >= min_hsp_len]
    base = _union(all_hits)
    return (_union(above_cut) / base) if base else 0.0


def _anchor_pident(tblastn_tsv: Path) -> float | None:
    """Identity of the best tblastn hit (by bitscore) of the reference to the assembly."""
    best = None
    try:
        with open(tblastn_tsv) as fh:
            for line in fh:
                parts = line.split('\t')
                if len(parts) >= 12 and (best is None or float(parts[11]) > best[0]):
                    best = (float(parts[11]), float(parts[2]))
    except (FileNotFoundError, ValueError):
        return None
    return best[1] if best else None


def _find_pident_cutoff(
    hits_tsv: Path,
    min_read_pident: float,
    valley_ratio: float = 0.25,
    min_cluster_reads: int = 20,
    hsp_len_frac: float = 0.8,
) -> tuple[float, int, dict]:
    """Separate the mitochondrial read population from NUMT / nuclear reads.

    Returns (pident_cutoff, min_hsp_len, info_dict). A read is kept only if its
    best HSP reaches both: the identity cutoff and the length floor.

    One (pident, length) pair per read, taken from its best HSP by bitscore --
    the hit _extract_hit_regions will extract. Clustering every HSP instead
    measures alignment fragments rather than read populations: tblastn reports a
    read that matches the whole gene at 91% a second time over a 25 aa window at
    100%, and in the stingless bee's ND4L those 33 short HSPs became the "high identity
    cluster", discarding the 628 full-length ones -- the long HSPs of those same
    33 reads among them.

    [a] Length floor. pident is only comparable between reads whose HSP covers a
    comparable span: a 25 aa window of a NUMT reaches 100% while the same read
    matches the whole gene at 90%. It is this floor, not the identity cutoff,
    that keeps the selection out of the reference-identical fringe -- in
    the stingless bee's ND5 the 23 reads at 100% identity to the congeneric reference
    align over 30 aa, while the real population is the 99 reads at 97% over
    500 aa, the divergence the curated ND5 has (97.4%). The floor is hsp_len_frac of the
    upper-quartile HSP length, which scales per gene (in the stingless bee: 175 aa for
    ATP6, 56 for ND4L, 40 for ND3) instead of assuming the hits reach the
    reference protein's length. The quartile and not the maximum: in ND3 the
    mitochondrial reads align over ~46 aa and a single 118 aa NUMT hit would have
    put the floor above every one of them.

    [b] Density valley. The mitochondrial population is the highest-identity mode
    separated from the rest by a dip in the 1-percentage-point histogram. The
    cutoff is the highest valley whose count is at most valley_ratio of the
    tallest bin above it and that still leaves min_cluster_reads reads above it.

    Both tests are shape-based, so neither depends on how many reads were
    sequenced. The earlier criterion did: it took the largest absolute gap
    between consecutive pidents and required 5% of the reads on each side. With
    ~500 reads a 1 pp gap exists; with the whole read set the largest gap measured
    0.08-0.41 pp in every gene, the test never fired, and the config floor let
    thousands of NUMT reads into the consensus (reference identity fell to 90.6%
    in CYTB, 88.5% in ND4, 86.5% in COX3; ND1 came out 642 nt instead of 882).

    min_cluster_reads is a depth requirement: a cluster that cannot carry a
    majority consensus is not worth cutting to, and the step is better off at the
    config floor. The default is well under the depth stingless bee has (the
    clusters hold 52-90 reads, and 20 or 50 give the same twelve cutoffs) so that
    a dataset with lower mitochondrial coverage still gets the separation instead
    of falling back to the floor and mixing NUMT reads into the consensus.

    In the stingless bee this selects 52-90 reads per gene, and their median identity to
    a congeneric reference is the identity the manually curated sequence has to it --
    ATP6 98.7, COX1 100, COX3 99.6, CYTB 98.7, ND4 98.4, ND5 97.4, ND6 95.8 (96.0
    curated) -- including in the two genes the previous criterion got wrong:
    COX2 99.6 against the 92.9 of the consensus built from the whole read set, and
    ND4L 98.6 against 87.8.

    If no valley qualifies, fall back to min_read_pident, the floor the caller
    passes: the config floor (default 75%), or lower when the assembly itself is
    further than that from the reference (see READ_PIDENT_BELOW_ANCHOR_PP).
    """
    # read_id -> (bitscore, pident, hsp_len, qstart, qend) of the best HSP so far.
    # qstart/qend are positions in the reference protein (the call's outfmt), and
    # serve to measure the coverage each candidate cutoff leaves standing.
    by_read: dict[str, tuple[float, float, int, int, int]] = {}
    try:
        with open(hits_tsv) as fh:
            for line in fh:
                if not line.strip() or line.startswith('#'):
                    continue
                parts = line.split('\t')
                if len(parts) < 10:
                    continue
                try:
                    pident, hsp_len = float(parts[2]), int(parts[3])
                    qstart, qend = int(parts[4]), int(parts[5])
                    bitscore = float(parts[9])
                except ValueError:
                    continue
                read_id = parts[1]
                if read_id not in by_read or bitscore > by_read[read_id][0]:
                    by_read[read_id] = (bitscore, pident, hsp_len, qstart, qend)
    except FileNotFoundError:
        return min_read_pident, 0, {}

    hits = [(pident, hsp_len) for _, pident, hsp_len, _, _ in by_read.values()]
    n_hits = len(hits)
    if n_hits < min_cluster_reads:
        return min_read_pident, 0, {}

    # ── [a] length floor ──────────────────────────────────────────────────────
    lengths = sorted(hsp_len for _, hsp_len in hits)
    min_hsp_len = int(hsp_len_frac * lengths[int(0.75 * n_hits)])
    pidents = sorted(p for p, hsp_len in hits if hsp_len >= min_hsp_len)
    if len(pidents) < min_cluster_reads:
        min_hsp_len = 0
        pidents = sorted(p for p, _ in hits)

    # ── [b] density valley ────────────────────────────────────────────────────
    low_bin  = int(pidents[0])
    n_bins   = 101 - low_bin
    counts   = [0] * n_bins
    for pident in pidents:
        counts[min(n_bins - 1, int(pident) - low_bin)] += 1
    main_mode = max(range(n_bins), key=lambda i: counts[i])

    # highest valley first: the cluster closest to the reference that still has
    # the depth to carry a consensus
    rejected: list[dict] = []
    for v in range(n_bins - 2, main_mode, -1):
        above = counts[v + 1:]
        peak  = max(above)
        if peak == 0 or counts[v] > valley_ratio * peak:
            continue
        cutoff = float(low_bin + v + 1)
        if cutoff <= min_read_pident:
            break
        n_high = sum(above)
        if n_high < min_cluster_reads:
            continue
        # How much of the reachable coverage this cutoff leaves standing. See
        # PIDENT_MIN_COVERAGE_FRAC: below the floor the "valley" is the edge of a
        # short-match peak, not a population, and the scan goes on downwards.
        cov_frac = _coverage_kept(by_read, cutoff, min_hsp_len)
        if cov_frac < PIDENT_MIN_COVERAGE_FRAC:
            rejected.append({"cutoff": cutoff, "coverage_frac": round(cov_frac, 3)})
            continue
        return cutoff, min_hsp_len, {
            "pident_coverage_frac":       round(cov_frac, 3),
            "pident_valleys_rejected":    rejected,
            "pident_cutoff_method":       "density_valley",
            "reads_pident_cutoff":        cutoff,
            "min_hsp_len_aa":             min_hsp_len,
            "reads_above_hsp_len_floor":  len(pidents),
            "pident_valley_count":        counts[v],
            "pident_peak_above_count":    peak,
            "reads_discarded_short_hsp":  n_hits - len(pidents),
            "reads_discarded_low_pident": len(pidents) - n_high,
            "numt_suspected":             True,
        }

    return min_read_pident, 0, {
        "pident_cutoff_method":       "config_floor",
        "pident_valleys_rejected":    rejected,
        "reads_pident_cutoff":        round(min_read_pident, 1),
        "min_hsp_len_aa":             0,
        "reads_above_hsp_len_floor":  len(pidents),
        "reads_discarded_short_hsp":  0,
        "reads_discarded_low_pident": sum(1 for p, _ in hits if p < min_read_pident),
    }


# The e-value of the read step is looser than the coordinate one, for two reasons.
# Here it selects nothing: the selection is done by the HSP length floor, the
# density valley and the stop filter, all later -- this threshold only sets the size
# of the set they will filter. And it has to be looser because the e-value scales
# with query length: the stingless bee ATP8 is 52 aa, and against the 8,895 reads
# of the locus its best hits sit at 1e-3, 25-26 aa of 52 (the least conserved
# protein of the mitogenome). At 1e-5 the gene leaves the step with zero reads and
# REJECTED_NO_READ_EVIDENCE, with the right coordinates.
_READS_TBLASTN_EVALUE = 1e-3


def _run_tblastn_vs_reads(prot_fa: Path, reads_fa: Path, genetic_code: int,
                           out_tsv: Path, evalue: float, max_targets: int) -> str:
    """tblastn of the reference protein against the reads, reporting every read.

    -max_target_seqs is the number of reads in the file, because BLAST's default
    is 500 and it is a reporting limit, not a search limit: it keeps the 500
    best-scoring subjects, so the step was choosing the read population before
    the pident and stop filters that exist to do the choosing -- 500 of the 8745
    reads whose hit covers COX2 in the stingless bee.
    """
    # -num_threads is silently ignored by tblastn when -subject is specified (known limitation).
    return run_pipeline([
        tool("tblastn"), "-query", prot_fa, "-subject", reads_fa,
        "-db_gencode", genetic_code, "-evalue", evalue,
        "-max_target_seqs", max_targets,
        "-outfmt", "6 qaccver saccver pident length qstart qend sstart send evalue bitscore",
        "-out", out_tsv])


def _extract_hit_regions(
    reads_fa: Path, hits_tsv: Path, ref_prot_len: int,
    min_pident: float = 0.0, min_hsp_len: int = 0,
) -> dict[str, tuple[str, str]]:
    """Extract full expected CDS from each read with a tblastn hit.

    Uses qstart/qend to extend the tblastn hit window to cover the full expected
    CDS length (same extension logic as _best_tblastn_coords): partial hits still
    recover the complete gene region from the read. For minus-strand hits
    (sstart > send), returns the reverse complement.
    A read whose best HSP falls below min_pident or min_hsp_len is excluded: a
    read is one molecule and belongs to one population, so both cutoffs are
    decided on the hit that will be extracted. Testing each HSP on its own lets a
    short high-identity HSP carry a read past the cutoff and then be extracted in
    place of the full-length hit.
    Returns {read_id: (core, wide)}, in coding orientation: core is the stretch of
    the reference protein's length, wide the same with READ_MARGIN_CODONS more on
    each side, as far as the read goes.
    """
    reads: dict[str, str] = {
        rec.id: str(rec.seq).upper()
        for rec in SeqIO.parse(str(reads_fa), "fasta")
    }
    # best hit per read: (sstart, send, qstart, qend, bitscore, pident, hsp_len)
    best: dict[str, tuple[int, int, int, int, float, float, int]] = {}
    try:
        with open(hits_tsv) as fh:
            for line in fh:
                if not line.strip() or line.startswith('#'):
                    continue
                parts = line.split('\t')
                if len(parts) < 10:
                    continue
                read_id  = parts[1]
                pident   = float(parts[2])
                hsp_len  = int(parts[3])
                qstart   = int(parts[4])
                qend     = int(parts[5])
                sstart   = int(parts[6])
                send     = int(parts[7])
                bitscore = float(parts[9])
                if read_id not in best or bitscore > best[read_id][4]:
                    best[read_id] = (sstart, send, qstart, qend, bitscore, pident, hsp_len)
    except (FileNotFoundError, ValueError):
        return {}

    regions: dict[str, tuple[str, str]] = {}
    margin = 3 * READ_MARGIN_CODONS
    for read_id, (sstart, send, qstart, qend, _, pident, hsp_len) in best.items():
        if pident < min_pident or hsp_len < min_hsp_len:
            continue
        seq = reads.get(read_id)
        if seq is None:
            continue
        n          = len(seq)
        ext_5prime = (qstart - 1) * 3
        ext_3prime = (ref_prot_len - qend) * 3
        if sstart <= send:
            # + strand: protein N-term at sstart, C-term at send
            s0 = max(0, sstart - 1 - ext_5prime)
            e0 = min(n, send + ext_3prime)
            core = seq[s0:e0]
            wide = seq[max(0, s0 - margin):e0 + margin]
        else:
            # - strand: protein N-term at sstart (high coord), C-term at send (low coord)
            s0 = max(0, send - 1 - ext_3prime)
            e0 = min(n, sstart + ext_5prime)
            core = str(Seq(seq[s0:e0]).reverse_complement())
            wide = str(Seq(seq[max(0, s0 - margin):e0 + margin]).reverse_complement())
        if core:
            regions[read_id] = (core, wide)
    return regions


def _mapped_reads(bam_path: Path, ref_name: str, strand: int) -> list[str]:
    """The aligned part of every read mapped to the region, in coding orientation.

    The read selection for Illumina. A 101-150 nt read covers 33-50 aa, so its identity
    to the reference protein tells how conserved that stretch is, not where the read
    comes from: against a reference of another genus, tblastn and the identity floor
    left a median 29-39 % of the gene under min_depth in the consensus refused for its
    boundaries, where the mapping covered all of it (two stingless bees, PE101 and
    PE150, 2026-12-22). NUMT reads that map here are left to the majority vote.

    Without the soft-clipped ends: in untrimmed libraries they are adapter (35-39 % of
    the reads of two fish libraries), and they filled the consensus with N.
    """
    with pysam.AlignmentFile(str(bam_path), "rb") as bam:
        seqs = [read.query_alignment_sequence.upper() for read in bam.fetch(ref_name)
                if read.query_sequence]
    return seqs if strand == 1 else [str(Seq(s).reverse_complement()) for s in seqs]


def _walk(left: str, right: str, nexts: dict[str, Counter], min_depth: int,
          maj_freq: float) -> str | None:
    """The bases the reads put between two words of FILL_KMER nt, or None.

    One base at a time, by min_depth and maj_freq among the reads that hold the last
    FILL_KMER bases. Stops without an answer where the reads do not agree, run out or
    come back to a word already seen (a repeat)."""
    seq, seen = left, {left}
    while not seq.endswith(right):
        counts = nexts.get(seq[-FILL_KMER:])
        if not counts:
            return None
        base, n = counts.most_common(1)[0]
        if n < min_depth or n / sum(counts.values()) < maj_freq:
            return None
        seq += base
        if seq[-FILL_KMER:] in seen:
            return None
        seen.add(seq[-FILL_KMER:])
    return seq[FILL_KMER:-FILL_KMER] if len(seq) >= 2 * FILL_KMER else None


def _fill_n_runs(region_fa: Path, reads_paths: list[str], preset: str, threads: int,
                 min_mq: int, min_depth: int, maj_freq: float
                 ) -> tuple[list[str], list[tuple[int, int, str]]]:
    """Cross the runs of N of region_fa with short reads, rewriting it where they do.

    A read that enters the run is soft-clipped there, one wholly inside it does not map,
    and runs over about 75 nt were left without support (2 of 62 restored over that
    size with 150 nt reads, against 56 of 62 with HiFi; benchmark, 2026-12-22). The
    words of the reads that map to the region, and of their mates, are walked from one
    edge to the other, whatever the length of the run, from either side.

    The filled region is only the frame the reads are mapped to again: the candidate is
    still the vote of the reads. Returns the commands and the runs filled, (start, end,
    bases), in positions of the region as it came.
    """
    header, seq = region_fa.read_text().split("\n")[:2]
    runs = [m.span() for m in re.finditer("N{%d,}" % FILL_MIN_RUN, seq)]
    if not runs:
        return [], []
    sam = region_fa.with_name("n_fill.bam")
    cmd = run_pipeline([tool("minimap2"), "-t", threads, *preset.split(), region_fa,
                        *reads_paths],
                       [tool("samtools"), "view", "-b", "-F", 2304, "-G", 12, "-o", sam])
    pairs: dict[str, list] = {}
    with pysam.AlignmentFile(str(sam), "rb") as bam:
        for read in bam:
            if read.query_sequence:
                pairs.setdefault(read.query_name, []).append(read)
    sam.unlink()
    nexts: dict[str, Counter] = {}
    for mates in pairs.values():
        if not any(not m.is_unmapped and m.mapping_quality >= min_mq for m in mates):
            continue
        for m in mates:
            fwd = m.query_sequence.upper()
            for s in (fwd, str(Seq(fwd).reverse_complement())):
                for i in range(len(s) - FILL_KMER):
                    nexts.setdefault(s[i:i + FILL_KMER], Counter())[s[i + FILL_KMER]] += 1

    fills = []
    for s, e in runs:
        left, right = seq[max(0, s - FILL_KMER):s], seq[e:e + FILL_KMER]
        if min(len(left), len(right)) < FILL_KMER or "N" in left + right:
            continue
        bases = _walk(left, right, nexts, min_depth, maj_freq)
        if bases is None:
            back = _walk(str(Seq(right).reverse_complement()),
                         str(Seq(left).reverse_complement()), nexts, min_depth, maj_freq)
            bases = None if back is None else str(Seq(back).reverse_complement())
        if bases is not None:
            fills.append((s, e, bases))
    for s, e, bases in reversed(fills):
        seq = seq[:s] + bases + seq[e:]
    if fills:
        region_fa.write_text(f"{header}\n{seq}\n")
    return [cmd], fills


def _filter_reads_by_stops(
    regions: dict[str, tuple[str, str]], genetic_code: int, max_internal_stops: int
) -> list[str]:
    """Keep reads whose core has ≤ max_internal_stops in at least one reading frame.

    regions is {read_id: (core, wide)} from _extract_hit_regions. Returns the wide
    sequence of each read that passes: the margins, past the gene's ends, hold stops
    that say nothing about the read.
    """
    result: list[str] = []
    for core, wide in regions.values():
        for offset in range(3):
            sub     = core[offset:]
            trimmed = sub[: (len(sub) // 3) * 3]
            if not trimmed:
                continue
            try:
                aa = str(Seq(trimmed).translate(table=genetic_code, to_stop=False))
            except Exception:
                continue
            if aa[:-1].count("*") <= max_internal_stops:
                result.append(wide)
                break
    return result


def _coding_anchor(region_fa: Path, gene_dir: Path, gene: str, strand: int) -> Path:
    """region.fa in the gene's coding orientation, to anchor the MAFFT alignment.

    The plus-strand file itself for a plus-strand gene; for a minus-strand one,
    anchor.fa, its reverse complement. Nothing maps consensus columns back to the
    molecule, so the frame being the reverse of the region costs nothing -- what
    matters is that the fragments and the frame are the same strand.
    """
    if strand != -1:
        return region_fa
    rec = next(SeqIO.parse(str(region_fa), "fasta"))
    anchor = gene_dir / "anchor.fa"
    anchor.write_text(f">region_{gene}_rc\n{str(rec.seq.reverse_complement()).upper()}\n")
    return anchor


def _mafft_consensus(
    seqs: list[str],
    anchor_fa: Path,
    gene_dir: Path,
    threads: int,
    gap_col_thr: float,
    maj_freq: float,
    min_depth: int,
    max_reads: int,
    window: tuple[int, int] | None = None,
) -> tuple[str, str, int, list[dict], list[int]]:
    """Align read regions onto the assembly region and call a column consensus.

    The assembly region (anchor_fa) is the alignment frame: MAFFT --addfragments
    places each read region against it, so column coordinates stay defined even
    when a single read covers only part of the gene. The anchor carries the very
    assembly error under repair, so it does not vote — only reads do.

    Column statistics count a read only where its aligned span covers the column.
    Counting gaps over all reads instead makes every column of a short-read
    alignment exceed gap_col_thr (a 150 bp read spans ~13% of a 1143 nt gene),
    which discards the whole consensus.

    A base needs min_depth reads that have a base there. Where the assembly has a
    base and the reads that few, between the first and the last supported column,
    the consensus gets an N and the position is reported: dropping the column would
    write a deletion no read shows. At the two ends such columns are trimmed, and
    an insertion that few reads cover is not written.

    window, in 0-based positions of the anchor, limits the columns called. Whole short
    reads are cut here and not before the alignment: a read reduced to the few bases it
    has inside the gene is misplaced, and the gene's ends came out with N.

    Returns (consensus, mafft command, reads used, two-base sites, unsupported
    positions): a site is a column whose two commonest bases pass
    two_base_sites.is_two_base, called or left as N, given by its 0-based position in
    the consensus, what the consensus has there and the base counts; unsupported
    positions are 0-based in the consensus too.
    """
    if max_reads > 0 and len(seqs) > max_reads:
        # Fixed seed: the audit log claims reproducibility.
        seqs = random.Random(0).sample(seqs, max_reads)

    frags_fa = gene_dir / "mafft_fragments.fa"
    out_fa   = gene_dir / "mafft_aligned.fa"
    frags_fa.write_text("".join(f">read_{i}\n{s}\n" for i, s in enumerate(seqs)))

    cmd = run_pipeline([tool("mafft"), "--addfragments", frags_fa, "--auto",
                        "--thread", threads, "--quiet", anchor_fa], stdout=out_fa)

    aligned = [str(rec.seq).upper() for rec in SeqIO.parse(str(out_fa), "fasta")]
    if len(aligned) < 2:
        return "", cmd, len(seqs), [], []

    anchor, reads_aln = aligned[0], aligned[1:]
    spans: list[tuple[int, int]] = []
    for s in reads_aln:
        cols = [i for i, c in enumerate(s) if c != '-']
        spans.append((cols[0], cols[-1]) if cols else (0, -1))

    consensus: list[str] = []
    split_sites: list[dict] = []
    unsupported: list[int] = []
    pending = 0  # anchor bases without support since the last supported column
    cols = range(len(anchor))
    if window is not None:
        bases = [i for i, c in enumerate(anchor) if c != '-']
        cols = range(bases[window[0]], bases[window[1] - 1] + 1)
    for col in cols:
        covering = [s[col] for s, (lo, hi) in zip(reads_aln, spans) if lo <= col <= hi]
        non_gap = [b for b in covering if b != '-']
        deleted = (len(covering) >= min_depth
                   and covering.count('-') / len(covering) > gap_col_thr)
        if not deleted and len(non_gap) < min_depth:
            if anchor[col] != '-':
                pending += 1
            continue
        if pending and consensus:
            unsupported += range(len(consensus), len(consensus) + pending)
            consensus += 'N' * pending
        pending = 0
        if deleted:
            continue
        counts = Counter(non_gap).most_common()
        top_base, top_count = counts[0]
        called = top_base if top_count / len(non_gap) >= maj_freq else 'N'
        if len(counts) > 1 and two_base_sites.is_two_base(top_count, counts[1][1],
                                                          len(non_gap)):
            split_sites.append({"consensus_pos": len(consensus), "called": called,
                                "base_counts": dict(counts)})
        consensus.append(called)

    return ''.join(consensus), cmd, len(seqs), split_sites, unsupported


# One residue: what an alignment shift at a divergent end is worth (see
# _scan_boundary_shifts). Real differences between windows are far larger: the
# stingless bee ND3 duplication 94.0 vs 97.4 % identity, a cut-off N-terminal 8-16
# residues.
BOUNDARY_MATCH_TOLERANCE = 1


def _scan_boundary_shifts(
    consensus_nt: str,
    ref_prot: str,
    genetic_code: int,
    shift_nt: int,
    tol_frac: float,
) -> str | None:
    """Find best reading frame / boundary by trimming up to shift_nt nt from each end.

    Tests all (d5, d3) pairs where d5, d3 ∈ [0, shift_nt], and all 3 reading frames.
    Accepts candidates with:
      - 0 internal stop codons
      - |aa_len - ref_prot_len| / ref_prot_len ≤ tol_frac
    Among valid candidates, prefers (in order):
      1. Most residues identical to the reference, counting as tied every window
         within BOUNDARY_MATCH_TOLERANCE of the best
      2. Starts with a start codon of the project's genetic code (CodonTable)
      3. Smallest length error at the two ends, counted one at a time: the
         residues the window has ahead of the reference's first one (or lacks), plus
         the length difference left once those are discounted

    Identity decides before length because several windows routinely tie on
    (start codon, length): with only those two keys the winner was whichever
    window sat furthest left, which is no criterion at all. In the stingless bee ND3
    that arbitrary choice took a window one nucleotide into the consensus,
    duplicating the gene's first four codons (MSLYMSLY...) and dropping the last
    four, over the correct window eleven nucleotides in -- same length, same
    non-canonical start, 94.0% identity against 97.4%. Neither has an internal
    stop, so nothing downstream catches it. Measured over the 11 genes of that
    run, identity in the tiebreak changes this one window and leaves every other
    candidate byte for byte identical.

    Identity also decides before the start codon. Until 2026-11-25 a fixed
    ATG/TTG set came first, and a downstream ATG/TTG beat the real ATA/ATT start,
    cutting off N-terminal residues the reference has: on the HiFi/ONT grid 42
    genes (M. javanica ND1/ND2/ATP6/COX3/CYTB 8-16 codons, V. berus ND2 11 codons,
    D. simulans ND1); the RefSeqs of those species start with neither ATG nor TTG
    in 12/12 (M. javanica), 7/13 (D. simulans) and 4/13 (V. berus) CDS. Identity
    counts matches over the reference length, so a cut-off N-terminal costs and an
    upstream extension the reference lacks gains nothing. The code's start codons
    only break ties: putting them first instead moved M. javanica COX2 (37 genes)
    from the TTA start of its RefSeq, which CodonTable 5 does not list, to an ATT
    three codons in. Replayed on the saved consensus of the 106 grid genes whose
    start differed: the 42 come back to the truth's start, COX2 and ND5 to the
    RefSeq's TTA, and none moves further from the truth than before.

    Ends are counted one at a time because a total length lets one cancel the other.
    A window moved by a codon has the reference's length and, where the end residues
    differ from the reference's anyway, as many matches. Once the reads were cut
    wider than the reference (READ_MARGIN_CODONS) such windows existed, and on the
    HiFi/ONT grid (2026-11-27) they won: G. vulgaris ND1 and G. jameensis CYTB took
    an ATT one codon ahead of the start and left the last codon out, being the
    leftmost of a full tie; M. javanica ND5, whose reference has one residue ahead
    of the gene's start, ran one codon past its end to make up the length. A window
    that starts where the reference does is ranked as before.

    The tolerance: a C-terminal that differs from the reference's lets the global
    alignment shift by a residue, so a window that drops the gene's last codons can
    score one match more. G. vulgaris ND5 (HiFi, a control with no injected error):
    1830 nt ending ...SIVL had 516 matches against L. lota's 612 aa, the whole gene
    of 1836 nt ending ...SIVLIY 515, so the gene lost IY and, with them, the TAA
    that _full_stop_after finds right after the full window.
    """
    starts = frozenset(CodonTable.unambiguous_dna_by_id[genetic_code].start_codons)

    windows = []  # (matches, no_start_codon, seq, protein), in scan order

    ref_prot_len = len(ref_prot)
    n = len(consensus_nt)

    for d5 in range(min(shift_nt + 1, n)):
        for d3 in range(min(shift_nt + 1, n - d5)):
            sub = consensus_nt[d5 : n - d3] if d3 > 0 else consensus_nt[d5:]
            if not sub:
                continue
            for frame in range(3):
                fseq    = sub[frame:]
                trimmed = fseq[: (len(fseq) // 3) * 3]
                if not trimmed:
                    continue
                try:
                    aa = str(Seq(trimmed).translate(table=genetic_code, to_stop=False))
                except Exception:
                    continue
                internal = aa[:-1].count("*") if len(aa) > 1 else 0
                if internal > 0:
                    continue
                len_diff = abs(len(aa.rstrip("*")) - ref_prot_len)
                if len_diff / ref_prot_len > tol_frac:
                    continue
                windows.append((_protein_matches(ref_prot, aa) or 0,
                                0 if trimmed[:3] in starts else 1, trimmed, aa))

    if not windows:
        return None
    # Within BOUNDARY_MATCH_TOLERANCE of the most matches, the start codon and then
    # the length error at the ends decide; on a full tie, the first window scanned.
    top = max(w[0] for w in windows)
    pool = [w for w in windows if w[0] >= top - BOUNDARY_MATCH_TOLERANCE]

    def end_error(aa: str) -> int:
        n_off = _n_terminal_offset(ref_prot, aa)
        return abs(n_off) + abs(len(aa.rstrip("*")) - ref_prot_len - n_off)

    return min(pool, key=lambda w: (w[1], end_error(w[3]), -w[0]))[2]


def _extend_to_stop(consensus: str, cand: str, genetic_code: int) -> str:
    """cand run on to the first in-frame stop of the consensus within the margin.

    The boundary scan ranks windows against the reference protein, so a gene longer
    than it at the 3′ end loses its last codons and the stop. Unchanged when cand
    already ends in a stop, when none is within READ_MARGIN_CODONS, or when an N
    comes first (that codon could be the stop). A gene ending in T or TA before an
    RNA is cut back at [9], where the RNA's place is known (_bases_before_rna).
    """
    if _is_stop(cand[-3:], genetic_code):
        return cand
    start = consensus.find(cand)  # cand is a slice of the consensus
    end = start + len(cand)
    for j in range(end, end + 3 * READ_MARGIN_CODONS, 3):
        codon = consensus[j:j + 3]
        if len(codon) < 3 or "N" in codon:
            break
        if _is_stop(codon, genetic_code):
            return consensus[start:j + 3]
    return cand


def _invalid_ends(seq: str, terminal_stop: bool, incomplete: str | None,
                  genetic_code: int) -> list[str]:
    """Which ends of a CDS are not a gene's: "5'" without a start codon of the
    genetic code, "3'" without a stop codon or a truncated T/TA before an RNA.
    """
    starts = CodonTable.unambiguous_dna_by_id[genetic_code].start_codons
    bad = [] if seq[:3].upper() in starts else ["5'"]
    if not (incomplete or (terminal_stop and len(seq) % 3 == 0)):
        bad.append("3'")
    return bad


def _validate_candidate(seq_nt: str, genetic_code: int, ref_protein: str) -> dict:
    try:
        # Whole codons: a truncated stop (T/TA) at the end is not translated.
        aa_full = str(Seq(seq_nt[: len(seq_nt) // 3 * 3]).translate(
            table=genetic_code, to_stop=False))
    except Exception:
        return {"internal_stops": 999, "terminal_stop": False,
                "n_fraction": 1.0, "aa_seq": "", "identity_pct": None, "coverage_pct": None}

    internal   = aa_full[:-1].count("*") if len(aa_full) > 1 else 0
    terminal   = bool(aa_full) and aa_full[-1] == "*"
    n_fraction = seq_nt.upper().count('N') / len(seq_nt) if seq_nt else 1.0

    identity_pct, coverage_pct = _protein_identity(ref_protein, aa_full)
    return {
        "internal_stops": internal,
        "terminal_stop":  terminal,
        "n_fraction":     round(n_fraction, 4),
        "aa_seq":         aa_full,
        "identity_pct":   identity_pct,
        "coverage_pct":   coverage_pct,
    }


def _nt_identity(a: str, b: str) -> float | None:
    """Nucleotide identity by global alignment, as a percentage."""
    if not a or not b:
        return None
    try:
        aligner = Align.PairwiseAligner()
        aligner.mode = "global"
        aligner.match_score      =  2
        aligner.mismatch_score   = -4
        aligner.open_gap_score   = -8
        aligner.extend_gap_score = -1
        aln = next(aligner.align(a.upper(), b.upper()))
        ra, qa = aln.aligned
        matches = sum(
            sum(1 for x, y in zip(a[rs:re].upper(), b[qs:qe].upper()) if x == y)
            for (rs, re), (qs, qe) in zip(ra, qa)
        )
        return round(matches / max(len(a), len(b)) * 100, 1)
    except Exception:
        return None


def _applied_cds_check(record, genetic_code: int, versions: dict) -> dict | None:
    """Does every CDS of the molecule still translate without an internal stop at the end of the run?

    A gene is validated when its candidate is built, but the splice of a
    neighbouring gene applied later can rewrite bases the two share and break the
    frame of the first -- which is what happened to ATP8 when the ATP6 repair
    inserted 3 nt into the 10 shared nt. The per-gene check does not see this,
    because it happens after it; this one does.

    Report only: changes neither sequence nor annotation.
    """
    ruins = {}
    for feat in record.features:
        if feat.type != "CDS":
            continue
        gene = _normalize_token(
            feat.qualifiers.get("gene", feat.qualifiers.get("product", ["?"]))[0]
        )
        try:
            nt = coding_nt(feat, record.seq)
            aa = str(Seq(nt[:len(nt) // 3 * 3]).translate(table=genetic_code))
        except Exception:
            continue
        n = aa.rstrip("*").count("*")
        if n:
            ruins[gene] = n
    if not ruins:
        return None
    return _make_entry(
        "(molecule)", "APPLIED_CDS_HAS_INTERNAL_STOP", "DIAGNOSE_ONLY", versions, [], 0, 0,
        evidence_extra={
            "type": "post_run_cds_translation",
            "genes_with_internal_stops": ruins,
            "reading": ("some CDS of the final molecule has an internal stop; its candidate "
                        "was validated without stops, so a later splice rewrote bases "
                        "shared with a neighbour"),
        },
    )


def _scaffold_check(
    scaffold_ids: list[tuple[str, float]], min_identity: float, versions: dict
) -> dict | None:
    """Is the input assembly the same molecule the reads came from?

    Each candidate is built from the reads and replaces a stretch of the assembly;
    repairing internal stops and boundaries changes few bases, so the identity
    between the two stays above 99% when the scaffold is right. If the median
    falls below min_identity in several genes, the selected reads do not come from
    the molecule the assembly represents, and the repairs are being grafted onto a
    scaffold of another molecule -- with that other molecule's coordinates,
    boundaries and missing genes, not the real one's.

    Measured on the stingless bee: candidates sit at 92-96% of the assembly in every
    gene, because the input assembly is a chimeric consensus of the NUMT family (a
    4.5 kb inverted duplication at 92% between copies) and not the mitochondrion --
    the mitochondrial reads sit ~8% away from it. That is why ND2 has no anchor:
    the locus does not exist in that scaffold.

    Report only: changes neither the sequence nor any gene's action.
    """
    if len(scaffold_ids) < 3:
        return None
    valores = sorted(v for _, v in scaffold_ids)
    mediana = valores[len(valores) // 2]
    if mediana >= min_identity:
        return None
    return _make_entry(
        "(scaffold)", "SCAFFOLD_MISMATCH", "DIAGNOSE_ONLY", versions, [], 0, 0,
        evidence_extra={
            "type": "candidate_vs_assembly_identity",
            "genes_measured": len(scaffold_ids),
            "scaffold_identity_median_pct": mediana,
            "scaffold_identity_min_pct": valores[0],
            "scaffold_identity_max_pct": valores[-1],
            "scaffold_min_identity_pct": min_identity,
            "per_gene": dict(sorted(scaffold_ids)),
            "reading": ("the selected reads do not come from the molecule the assembly "
                        "represents; local repairs are being grafted onto another "
                        "scaffold, and genes missing from it have no anchor"),
        },
    )


def _protein_alignment(ref_prot: str, query_prot: str):
    """Aligned ranges (reference, query) of the global alignment of two proteins."""
    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    aligner.substitution_matrix = Align.substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score   = -11
    aligner.extend_gap_score = -1
    # Ambiguous codons translate to letters BLOSUM62 lacks (J = I/L): align them as X.
    ok = set(aligner.substitution_matrix.alphabet)
    ref_prot, query_prot = ("".join(c if c in ok else "X" for c in s)
                            for s in (ref_prot, query_prot))
    return next(aligner.align(ref_prot, query_prot)).aligned


def _n_terminal_offset(ref_prot: str, query_prot: str) -> int:
    """Residues query_prot has ahead of ref_prot's first one, negative when it starts
    past it, from the first aligned pair."""
    ref_ranges, qry_ranges = _protein_alignment(ref_prot.rstrip("*"),
                                                query_prot.rstrip("*"))
    return int(qry_ranges[0][0] - ref_ranges[0][0])


def _protein_matches(ref_prot: str, query_prot: str) -> int | None:
    """Identical residues in the global alignment of query_prot to ref_prot."""
    ref_clean = ref_prot.rstrip("*")
    qry_clean = query_prot.rstrip("*")
    if not ref_clean or not qry_clean:
        return None
    try:
        ref_ranges, qry_ranges = _protein_alignment(ref_clean, qry_clean)
        return sum(
            sum(1 for a, b in zip(ref_clean[rs:re], qry_clean[qs:qe]) if a == b)
            for (rs, re), (qs, qe) in zip(ref_ranges, qry_ranges)
        )
    except Exception:
        return None


def _protein_identity(ref_prot: str, query_prot: str) -> tuple[float | None, float | None]:
    matches = _protein_matches(ref_prot, query_prot)
    if matches is None:
        return None, None
    ref_len = len(ref_prot.rstrip("*"))
    identity_pct = round(matches / ref_len * 100, 1)
    coverage_pct = round(len(query_prot.rstrip("*")) / ref_len * 100, 1)
    return identity_pct, coverage_pct


def _align_end(window: str, seg: str, at_start: bool,
               flank: str = "") -> int | None:
    """Where seg's first (at_start) or last base sits in window, by alignment.

    seg must align end to end with at most END_ALIGN_MAX_EDITS edits (mismatch, N,
    indel), and the next best placement, with the first one masked, must be at
    least END_ALIGN_MIN_MARGIN edits worse. Otherwise None.

    flank is what the consensus has beyond that end: with it, the end found by seg
    is settled by _cut_by_flank.
    """
    # An indel costs more than a mismatch and a match together, so a changed first
    # or last base is not read as a 1 nt shift of the end (at -2 the two tie).
    al = Align.PairwiseAligner(mode="global", match_score=1, mismatch_score=-1,
                               open_gap_score=-3, extend_gap_score=-3,
                               end_deletion_score=0)
    aln = al.align(window, seg)[0]
    tb, qb = aln.aligned
    if qb[0][0] != 0 or qb[-1][1] != len(seg):
        return None
    edits = len(seg) - sum(q1 - q0 for q0, q1 in qb)
    edits += sum(tb[i + 1][0] - tb[i][1] for i in range(len(tb) - 1))
    edits += sum(window[t0 + i] != seg[q0 + i]
                 for (t0, t1), (q0, _) in zip(tb, qb) for i in range(t1 - t0))
    if edits > END_ALIGN_MAX_EDITS:
        return None
    t0, t1 = int(tb[0][0]), int(tb[-1][1])
    masked = window[:t0] + "N" * (t1 - t0) + window[t1:]
    # Each edit lowers the score by 2 (mismatch) or 4 (indel).
    if aln.score - al.score(masked, seg) < 2 * END_ALIGN_MIN_MARGIN:
        return None
    near = t0 if at_start else t1
    if not flank:
        return near
    if at_start:   # the same problem read backwards
        return len(window) - _cut_by_flank(window[::-1], seg[::-1], flank[::-1],
                                           len(window) - near)
    return _cut_by_flank(window, seg, flank, near)


def _cut_by_flank(window: str, seg: str, flank: str, near: int) -> int:
    """Where to cut window so that seg ends there and flank starts there.

    seg alone cannot tell a substituted codon from a deleted one: the bases after
    the deletion match it in part, the end moved onto them and the splice deleted
    them (M. javanica COX2, stop TAG missing before TCG; benchmark grid
    2026-11-27). Each cut within len(flank) of near is scored as seg ending on it
    plus flank starting on it, the far part of flank free; a gap cannot run across
    the cut. Ties go to the cut that keeps the flank best: TAG deleted before TCG
    scores the same as the cut one base on, where the T of the flank would be lost.
    """
    scores = dict(mode="global", match_score=1, mismatch_score=-1,
                  open_gap_score=-3, extend_gap_score=-3)
    head = Align.PairwiseAligner(**scores)
    head.open_left_deletion_score = head.extend_left_deletion_score = 0
    tail = Align.PairwiseAligner(**scores)
    tail.open_right_deletion_score = tail.extend_right_deletion_score = 0
    tail.open_right_insertion_score = tail.extend_right_insertion_score = 0

    def score(cut: int) -> tuple[float, float]:
        rest = window[cut:cut + 2 * len(flank)]
        after = tail.score(rest, flank) if rest else 0.0
        return head.score(window[max(0, cut - 2 * len(seg)):cut], seg) + after, after

    return max(range(max(1, near - len(flank)),
                     min(len(window), near + len(flank)) + 1), key=score)


def _candidate_footprint(seq, start0: int, end0: int, strand: int, cand: str,
                         pad: int, k: int = 20, consensus: str = "",
                         circular: bool = False
                         ) -> tuple[int | None, int | None, str]:
    """Where each of the candidate's two ends sits in the molecule, near the anchor.

    Looks for the candidate's first and last k nt (on the plus strand) inside
    [start0 - pad, end0 + pad). An end that occurs exactly once there is placed by
    it. An end that is not found (the repair itself sits in the first or last k nt,
    the consensus left an N there, or the assembly differs from the reads) is placed
    by aligning its END_ALIGN_NT nt, together with up to READ_MARGIN_CODONS of the
    consensus beyond it (_align_end). A repeated k-mer is never placed by alignment.
    An end that alignment cannot place (an N stretch across it) is placed by those
    flanking nt alone, when all of them occur exactly once within pad of the
    anchor's end: G. jameensis ND2, N after the first 4 nt, was left on an anchor
    starting 6 nt early and the splice deleted them (benchmark grid 2026-11-27).
    On a circular molecule the search goes on past the ends of the linear sequence,
    and an end found there comes out below 0 or above its length.

    Returns (start, end, method), plus strand, None for an end left to the anchor.
    method: "candidate_ends" (both exact), "candidate_ends_aligned" (both placed,
    at least one by alignment), "candidate_ends_flank" (both placed, at least one
    by the flank alone), "one_end_anchored", "anchor_span" (neither).
    """
    plus = (cand if strand == 1 else str(Seq(cand).reverse_complement())).upper()
    if len(plus) < max(2 * k, END_ALIGN_NT):
        return None, None, "anchor_span"
    i = consensus.find(cand)
    up = dn = ""
    margin = 3 * READ_MARGIN_CODONS
    if i >= 0:
        up = consensus[max(0, i - margin):i]
        dn = consensus[i + len(cand):i + len(cand) + margin]
    if strand == -1:
        up, dn = (str(Seq(s).reverse_complement()) for s in (dn, up))
    if circular:
        w0, w1 = start0 - pad, end0 + pad
        turn = str(seq).upper()
        window = (turn[w0:] if w0 < 0 else "") + turn[max(0, w0):w1] \
            + turn[:max(0, w1 - len(turn))]
    else:
        w0 = max(0, start0 - pad)
        window = str(seq[w0:min(len(seq), end0 + pad)]).upper()

    def place(at_start: bool) -> tuple[int | None, str]:
        kmer = plus[:k] if at_start else plus[-k:]
        n = window.count(kmer)
        if n == 1:
            return w0 + window.find(kmer) + (0 if at_start else k), "exact"
        if n:
            return None, ""
        seg = plus[:END_ALIGN_NT] if at_start else plus[-END_ALIGN_NT:]
        flank = up if at_start else dn
        pos = _align_end(window, seg, at_start, flank)
        if pos is not None:
            return w0 + pos, "aligned"
        if len(flank) == margin and window.count(flank) == 1:
            pos = w0 + window.find(flank) + (margin if at_start else 0)
            if abs(pos - (start0 if at_start else end0)) <= pad:
                return pos, "flank"
        return None, ""

    (s, s_how), (e, e_how) = place(True), place(False)
    # The ends have to make a span, with the anchor standing in for a missing one.
    if (start0 if s is None else s) >= (end0 if e is None else e):
        s = e = None
    if s is None and e is None:
        method = "anchor_span"
    elif s is None or e is None:
        method = "one_end_anchored"
    elif "flank" in (s_how, e_how):
        method = "candidate_ends_flank"
    else:
        method = ("candidate_ends" if s_how == e_how == "exact"
                  else "candidate_ends_aligned")
    return s, e, method


def _place_candidate(consensus: str, scan_seq: str, ref_prot: str,
                     genetic_code: int, seq: str, anchor: tuple[int, int],
                     strand: int, shift_nt: int, tol_frac: float, circular: bool,
                     record, splices) -> tuple[str, str, int | None, int | None, str]:
    """The candidate to splice and where its two ends sit in the input molecule.

    It is the boundary scan's window run on to the consensus' next stop
    (_extend_to_stop), except in two cases.

    An end lies past the end of the linear sequence (a gene across the origin of a
    circular molecule; G. jameensis ND2, whose splice wrote 5 nt twice, controls
    included): the consensus is cut where the sequence ends and scanned again.

    The stop the extension added lies in an RNA of the same strand with nothing of
    it before: a CDS does not run through an RNA, and the window as scanned stands,
    for [9] to complete with T or TA (V. berus and G. vulgaris, where cutting the
    stop left CDS with neither stop nor T).

    Returns (candidate, scanned window, start, end, footprint method), start and
    end on the plus strand, None for an end left to the anchor; the method is
    "crosses_origin", with both ends None, when no window fits.
    """
    def place(cand):
        return _candidate_footprint(seq, *anchor, strand, cand, shift_nt,
                                    consensus=consensus, circular=circular)

    cand = _extend_to_stop(consensus, scan_seq, genetic_code)
    lo, hi, method = place(cand)
    left = max(0, -lo) if lo is not None else 0
    right = max(0, hi - len(seq)) if hi is not None else 0
    if left or right:
        over5, over3 = (left, right) if strand == 1 else (right, left)
        i = consensus.find(cand)
        fit = consensus[i + over5:i + len(cand) - over3]
        again = _scan_boundary_shifts(fit, ref_prot, genetic_code, shift_nt, tol_frac)
        if again is None:
            return cand, scan_seq, None, None, "crosses_origin"
        # No flank past the end of the sequence; the one on the side that fits stays.
        consensus = consensus[i + over5 if over5 else 0:
                              i + len(cand) - over3 if over3 else None]
        scan_seq, cand = again, _extend_to_stop(fit, again, genetic_code)
        lo, hi, method = place(cand)
        if (lo is not None and lo < 0) or (hi is not None and hi > len(seq)):
            return cand, scan_seq, None, None, "crosses_origin"
    three = hi if strand == 1 else lo
    if cand != scan_seq and three is not None and _is_stop(cand[-3:], genetic_code):
        s = _lift(three, splices) - (3 if strand == 1 else 0)
        if _bases_before_rna(record, s, s + 3, strand, cand[-3:]) == 0:
            cand = scan_seq
            lo, hi, method = place(cand)
    return cand, scan_seq, lo, hi, method


def _lift(pos: int, splices: list[tuple[int, str, str]]) -> int:
    """Where a boundary of the input molecule sits in the record after the splices.

    Anchors and footprints are measured on the input molecule, and by the time a
    gene is spliced the record has been rewritten by the genes applied before it.
    Stingless bee ND4, annotated at 17004 and anchored by [0] at 4966, removed 35 nt
    upstream of CYTB, ND6 and ND4L: spliced on input coordinates, the three landed
    35, 35 and 19 nt off (ND4L also pushed by a tRNA no longer there), leaving a
    copy of one end of the gene and deleting as much at the other. Excised and
    inserted sizes stay the same, so the length budget does not see it.

    splices holds (start0, replaced, inserted), plus strand, in the order applied,
    start0 being in the record as that splice found it. A boundary inside a
    replaced stretch (overlapping genes) follows its bases, by alignment.
    """
    for s, old, new in splices:
        if pos >= s + len(old):
            pos += len(new) - len(old)
        elif pos > s:
            al = Align.PairwiseAligner(mode="global", match_score=1, mismatch_score=-1,
                                       open_gap_score=-3, extend_gap_score=-1)
            off, moved = pos - s, len(new)
            for (t0, t1), (q0, _) in zip(*al.align(old, new)[0].aligned):
                if off <= t1:
                    moved = q0 + max(0, off - t0)
                    break
            pos = s + int(moved)
    return pos


def _settle_on_record(seq: str, pos: int, cand: str, at_start: bool,
                      k: int = 20) -> int:
    """A lifted boundary, moved to where the record has the candidate's end exactly.

    An earlier splice rewrites the bases two overlapping genes share. Where it added
    or removed one beside a boundary of this gene, the alignment in _lift cannot say
    which side of the boundary it falls on: G. jameensis CYTB got back an A of a
    homopolymer 8 nt into the gene, and the splice of ND6, which ends there, took
    that A in and wrote its own end over it (benchmark grid 2026-11-27). The
    candidate's own end settles it: when its first (at_start) or last k nt, on the
    plus strand, occur exactly once within k nt of pos, the boundary is there.
    Otherwise pos stands.
    """
    kmer = cand[:k] if at_start else cand[-k:]
    offset = 0 if at_start else k
    w0 = max(0, pos - offset - k)
    window = seq[w0:pos - offset + 2 * k]
    if window.count(kmer) != 1:
        return pos
    found = w0 + window.find(kmer) + offset
    return found if abs(found - pos) < k else pos


def _apply_to_record(record, gene: str, start0: int, end0: int, strand: int,
                     new_seq: str, genetic_code: int) -> None:
    """Replace record.seq[start0:end0] with new_seq and move all feature coordinates.

    new_seq must be in coding orientation (5'→3' of gene). For minus-strand genes
    the assembly stores the reverse complement, so we RC before splicing.
    """
    asm_seq = (str(Seq(new_seq).reverse_complement()) if strand == -1 else new_seq)
    old_seq = str(record.seq[start0:end0]).upper()
    new_len = len(asm_seq)
    delta   = new_len - (end0 - start0)
    before  = str(record.seq).upper()

    record.seq = record.seq[:start0] + Seq(asm_seq) + record.seq[end0:]

    def lift(pos):
        return _lift(pos, [(start0, old_seq, asm_seq.upper())])

    def moved(p0, p1):
        if p1 <= start0:
            return p0, p1
        if p0 >= end0:
            return p0 + delta, p1 + delta
        if p0 > start0 and p1 > end0:
            # The feature starts inside the edited stretch and leaves it: its content
            # was shifted, not stretched. Shift both coordinates by delta. One that
            # starts WHERE the stretch does keeps its start (below): shifting it gave
            # COX1's "gene" at the start of the molecule location -1.
            #
            # The old rule moved only the end and kept the start, which is right for
            # a feature that CONTAINS the edit (an insertion inside a gene lengthens
            # the gene), and wrong for a feature that merely overlaps. In the
            # stingless bee ATP8/ATP6 pair this corrupted ATP8: the ATP6 repair
            # inserts 3 nt (678 -> 681) inside the 10 nt the two share, and ATP8,
            # applied earlier at 2220..2375 with 156 nt and 0 stops, was stretched
            # to 2220..2378, 159 nt, reading an internal stop. Shifted, it lands at
            # 2223..2378 — the same 156 nt, clean frame, 51 aa, and the 10 nt
            # overlap the manual curation has.
            #
            # In an overlapping pair one gene's boundary constrains the other's: the
            # shared bases are the same and there is no version in which each has its
            # own. The gene with more evidence decides (here ATP6, a 227 aa anchor at
            # 100% coverage against 20 of 52 aa for ATP8).
            #
            # A deletion that would shift the start out of the new stretch moves it
            # with its bases instead.
            s0 = p0 + delta
            return (s0 if s0 >= start0 else lift(p0)), p1 + delta
        # An end inside the edited stretch follows its bases: left where it was, a
        # tRNA inside a deletion pointed at what used to come after it.
        return (lift(p0) if p0 > start0 else p0), lift(p1)

    def part(p):
        """Where a part of another feature lands.

        An indel inside a repeat has no one place. Where another placement leaves
        the feature's bases as they were, that one is taken: two genes sharing a
        run of A got the A given back to one of them stuck onto the other.
        """
        p0, p1 = int(p.start), int(p.end)
        a, b = moved(p0, p1)
        kept = before[p0:p1]
        if delta and str(record.seq[a:b]).upper() != kept:
            for c, d in ((p0, p1), (p0 + delta, p1 + delta), (a, p1), (a, p1 + delta),
                         (p0, b), (p0 + delta, b)):
                if str(record.seq[c:d]).upper() == kept:
                    a, b = c, d
                    break
        return FeatureLocation(a, b, strand=p.strand)

    target_gene    = _normalize_token(gene)
    target_updated = False
    new_features: list = []

    for feat in record.features:
        # A feature without /gene or /product is nobody's: it is moved, never taken
        # for the gene under repair.
        is_same_gene = (
            feat.type in ("CDS", "gene")
            and _normalize_token(
                feat.qualifiers.get("gene", feat.qualifiers.get("product", [""]))[0]
            ) == target_gene
        )

        if is_same_gene:
            fs, fe = int(feat.location.start), int(feat.location.end)
            if fe <= start0 or fs >= end0:
                continue  # stale same-gene annotation outside repair region — drop it
            if feat.type == "CDS":
                # The strand is the one the candidate was validated on.
                feat.location = FeatureLocation(start0, start0 + new_len, strand=strand)
                feat.qualifiers.pop("transl_except", None)
                if "codon_start" in feat.qualifiers:
                    feat.qualifiers["codon_start"] = [1]
                target_updated = True
                new_features.append(feat)
                continue

        # Each part moves on its own. A feature across the origin
        # (join(17277..17337,1..5)) has start 0 and end len(seq) as a whole: handled
        # as one span it became a tRNA the length of the molecule, which went into
        # the output and made _full_stop_after refuse every stop after it (HiFi/ONT
        # grid, 2026-11-25: 4 of 574 outputs).
        parts = [part(p) for p in feat.location.parts]
        feat.location = parts[0] if len(parts) == 1 else CompoundLocation(parts)
        new_features.append(feat)

    record.features = new_features

    # No CDS feature of this gene overlapped the repaired region: annotate the new
    # sequence, or the repair would leave it without a CDS.
    if not target_updated:
        record.features.append(SeqFeature(
            FeatureLocation(start0, start0 + new_len, strand=strand),
            type="CDS",
            qualifiers={
                "gene":         [gene],
                "codon_start":  [1],
                "transl_table": [str(genetic_code)],
                "note":         ["APPLIED_local_consensus; recovered by read-based majority consensus"],
            },
        ))


def _neighbour_regression(record, gene: str, start0: int, end0: int, strand: int,
                          new_seq: str, genetic_code: int) -> dict[str, str]:
    """What the splice would break in the features of the other genes.

    A CDS regresses when it gains an internal stop, loses its stop codon or changes
    length by other than a multiple of three; a CDS or RNA when nothing of it is
    left. {feature name: what happens}; empty when the edit leaves them as they were.
    """
    trial = copy.deepcopy(record)
    target = _normalize_token(gene)

    def state(f):
        nt = str(f.extract(trial.seq))
        cds = coding_nt(f, trial.seq)
        aa = str(Seq(cds[:len(cds) // 3 * 3]).translate(table=genetic_code))
        stop = len(cds) % 3 == 0 and aa.endswith("*")
        return len(nt), aa.count("*") - stop, stop

    others = [(f, state(f)) for f in trial.features
              if f.type in ("CDS", *_RNA_TYPES)
              and not (f.type == "CDS" and _normalize_token(feature_name(f)) == target)]
    _apply_to_record(trial, gene, start0, end0, strand, new_seq, genetic_code)

    broken: dict[str, str] = {}
    for f, (length, stops, stop) in others:
        if not len(f.location):
            broken[feature_name(f)] = "removed"
            continue
        if f.type != "CDS":
            continue
        new_length, new_stops, new_stop = state(f)
        what = []
        if new_stops > stops:
            what.append(f"{new_stops - stops} new internal stop(s)")
        if stop and not new_stop:
            what.append("loses its stop codon")
        if (new_length - length) % 3:
            what.append(f"frame shifted ({new_length - length:+d} nt)")
        if what:
            broken[feature_name(f)] = ", ".join(what)
    return broken


def _run_blastn(query_fa: Path, genome_fa: Path, out_tsv: Path, evalue: float) -> str:
    # -task blastn (word size 11), not the default megablast (word size 28): the
    # assembly region under repair is degraded, which is why the gene was flagged.
    # -num_threads is silently ignored when -subject is given (same as tblastn).
    #
    # -dust no, because DUST masks the query and blastn's soft masking keeps the
    # masked stretches out of word finding: with no seed there is no hit at all,
    # so an AT-rich candidate fails to anchor and the gene is reported as absent
    # from the assembly. Measured over 20 seeds per composition, candidate
    # against a copy degraded 10%, with the floors below applied:
    #
    #   composition   DUST default        -dust no
    #   AT 85%        anchored 20/20      20/20, all correct
    #   AT 93%        anchored  9/20      20/20, all correct
    #   AT 97%        anchored  0/20      20/20, all correct
    #   C(AT)n array  anchored  0/20      20/20, all correct
    #
    # Two things make this safe. It changes nothing below ~90% A+T, where
    # ordinary metazoan CDS sit, so no gene that anchors today stops anchoring.
    # And the extra hits it exposes in low-complexity sequence never won: the
    # real hit keeps the best bitscore at full query coverage, and
    # BLASTN_ANCHOR_MIN_PIDENT/MIN_QCOV drop the noise, which is what
    # _best_blastn_coords selects on. The anchor was correct in 80 of 80 runs.
    #
    # Not to be confused with the read-backbone misuse recorded in the brief,
    # where -dust no on a raw blastn listing was read as "the gene is present in
    # this read". There the consumer was a hit count with no floors; here it is
    # _best_blastn_coords, which ranks by bitscore behind an identity and a
    # coverage floor.
    return run_pipeline([
        tool("blastn"), "-task", "blastn", "-query", query_fa, "-subject", genome_fa,
        "-evalue", evalue, "-dust", "no", "-outfmt", 6, "-out", out_tsv])


def _best_blastn_coords(blastn_tsv: Path, query_len: int) -> tuple[int, int, int] | None:
    """Best blastn format-6 hit → (start0, end0, strand).

    Mirrors _best_tblastn_coords, with the query in nucleotides (no ×3) plus
    identity and coverage floors. Without them a long AT-rich noise alignment can
    outscore nothing at all and anchor the splice at an unrelated locus.
    """
    best_score = -1.0
    best: tuple[int, int, int, int] | None = None
    try:
        with open(blastn_tsv) as fh:
            for line in fh:
                if not line.strip() or line.startswith('#'):
                    continue
                parts = line.split('\t')
                if len(parts) < 12:
                    continue
                pident = float(parts[2])
                qstart, qend = int(parts[6]), int(parts[7])
                sstart, send = int(parts[8]), int(parts[9])
                score = float(parts[11])
                if pident < BLASTN_ANCHOR_MIN_PIDENT:
                    continue
                if (qend - qstart + 1) / query_len < BLASTN_ANCHOR_MIN_QCOV:
                    continue
                if score > best_score:
                    best_score = score
                    best = (sstart, send, qstart, qend)
    except (FileNotFoundError, ValueError):
        return None
    if best is None:
        return None

    sstart, send, qstart, qend = best
    ext_5prime = qstart - 1
    ext_3prime = query_len - qend
    if sstart <= send:
        start0 = sstart - 1 - ext_5prime
        end0   = send + ext_3prime
    else:
        start0 = send - 1 - ext_3prime
        end0   = sstart + ext_5prime
    return max(0, start0), end0, (1 if sstart <= send else -1)


def _tool_versions() -> dict:
    def _v(cmd: list[str], parse):
        try:
            r = subprocess.run(cmd, capture_output=True, text=True)
            return parse((r.stdout or "") + (r.stderr or ""))
        except Exception:
            return "unknown"

    return {
        "minimap2":  _v([tool("minimap2"), "--version"],  lambda s: s.strip().split()[0]),
        "samtools":  _v([tool("samtools"), "--version"],  lambda s: s.split("\n")[0].split()[-1]),
        "tblastn":   _v([tool("tblastn"),  "-version"],   lambda s: s.split("\n")[0].split()[-1]),
        "mafft":     _v([tool("mafft"),    "--version"],  lambda s: s.strip().split("\n")[0]),
        "pysam":     pysam.__version__,
        "biopython": __import__("Bio").__version__,
    }


def _make_entry(
    gene: str,
    prob_type: str,
    action: str,
    versions: dict,
    cmds: list[str],
    stops_bef: int,
    stops_aft: int,
    evidence_extra: dict | None = None,
    candidate: dict | None = None,
) -> dict:
    return {
        "timestamp": datetime.utcnow().strftime("%Y-%m-%dT%H:%M:%S"),
        "run_id": _RUN_ID,
        "gene": gene,
        "problem": prob_type,
        "evidence": {
            "type": "reads_tblastn_mafft_consensus",
            "stop_codons_before": stops_bef,
            "stop_codons_after":  stops_aft,
            **(evidence_extra or {}),
        },
        "candidate": candidate,
        "action": action,
        "tools": versions,
        "commands": cmds,
        "mitocurator_version": "0.1.0-dev",
    }


def _append_audit(audit_path: Path, entry: dict) -> None:
    with open(audit_path, "a", encoding="utf-8") as fh:
        fh.write(json.dumps(entry, ensure_ascii=False) + "\n")
