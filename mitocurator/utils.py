from __future__ import annotations
from pathlib import Path
import os
import shlex
import subprocess
import shutil
import yaml
from Bio.Seq import Seq
from typing import Any, Dict, List, Optional

DEFAULT_PARAMS = Path(__file__).parent / "assets" / "default_params.yaml"


def _deep_merge(base: Dict[str, Any], over: Dict[str, Any]) -> Dict[str, Any]:
    """`over` on top of `base`, recursing into dicts, replacing everything else.

    A list is replaced, not concatenated: `control_region_flanks: []` has to be
    able to turn flank detection off. An explicit `null` also replaces, for the
    same reason.
    """
    merged = dict(base)
    for key, value in (over or {}).items():
        if isinstance(value, dict) and isinstance(merged.get(key), dict):
            merged[key] = _deep_merge(merged[key], value)
        else:
            merged[key] = value
    return merged


def load_config(path: str | Path) -> Dict[str, Any]:
    """The user's config merged over the package defaults.

    mitocurator/assets/default_params.yaml carries every parameter that has a
    default; the user's file only has to declare what is specific to the run.
    The defaults the calling code still passes to `safe_get` are the same values
    and stay as a backstop — tests/test_default_params.py is what keeps the two
    from drifting apart.
    """
    with open(DEFAULT_PARAMS, "r", encoding="utf-8") as handle:
        defaults = yaml.safe_load(handle) or {}
    with open(path, "r", encoding="utf-8") as handle:
        user = yaml.safe_load(handle) or {}
    config = _deep_merge(defaults, user)
    _TOOL_PATHS.clear()
    _TOOL_PATHS.update({k: v for k, v in (config.get("tools") or {}).items()
                        if isinstance(v, str)})
    return config


# The executables of the config's `tools` block, set by load_config, so that what
# check-tools reports is what runs.
_TOOL_PATHS: Dict[str, str] = {}


def tool(name: str) -> str:
    """The executable to call for *name*: tools.<name>, else *name* on the PATH."""
    return _TOOL_PATHS.get(name, name)


def run_pipeline(*cmds: list, stdout: Path | None = None) -> str:
    """Run cmds[0] | cmds[1] | ... without a shell and fail if any of them fails.

    A shell pipeline reports the status of its last command only: a mapper that died
    half way left a BAM that looked complete. stdout: file for the last command's
    output, removed on failure. Returns the command line, for the audit log.
    """
    cmds = [[str(a) for a in c] for c in cmds]
    out = open(stdout, "w") if stdout else None
    procs: list = []
    try:
        for i, cmd in enumerate(cmds):
            last = i == len(cmds) - 1
            procs.append(subprocess.Popen(
                cmd, stdin=procs[-1].stdout if procs else None,
                stdout=out if last else subprocess.PIPE))
            if i:
                procs[i - 1].stdout.close()  # so that the writer sees a broken pipe
        codes = [p.wait() for p in procs]
    finally:
        for p in procs:
            if p.poll() is None:
                p.kill()
        if out:
            out.close()
    line = " | ".join(shlex.join(c) for c in cmds)
    if any(codes):
        if stdout:
            Path(stdout).unlink(missing_ok=True)
        failed = ", ".join(f"{c[0]} exited {r}" for c, r in zip(cmds, codes) if r)
        raise RuntimeError(f"Command failed ({failed}): {line}")
    return line + (f" > {shlex.quote(str(stdout))}" if stdout else "")

def ensure_dir(path: str | Path) -> Path:
    p = Path(path)
    p.mkdir(parents=True, exist_ok=True)
    return p

def run_cmd(cmd: List[str], log_file: Optional[Path] = None, check: bool = True) -> subprocess.CompletedProcess:
    if log_file:
        with open(log_file, "w", encoding="utf-8") as log:
            log.write("COMMAND:\n" + " ".join(cmd) + "\n\n")
            p = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, text=True)
    else:
        p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if check and p.returncode != 0:
        raise RuntimeError(f"Command failed ({p.returncode}): {' '.join(cmd)}")
    return p

def which_or_path(value: str | None) -> str | None:
    if not value:
        return None
    if "/" in value:
        return value if Path(value).is_file() and os.access(value, os.X_OK) else None
    return shutil.which(value)

def safe_get(d: Dict[str, Any], keys: List[str], default=None):
    cur = d
    for k in keys:
        if not isinstance(cur, dict) or k not in cur:
            return default
        cur = cur[k]
    return cur


def _run_tblastn(protein_fa: Path, genome_fa: Path, genetic_code: int,
                 out_tsv: Path, threads: int, evalue: float, seg: bool = True) -> str:
    return run_pipeline([
        tool("tblastn"), "-query", protein_fa, "-subject", genome_fa,
        "-db_gencode", genetic_code, "-evalue", evalue, *([] if seg else ["-seg", "no"]),
        "-outfmt", 6, "-num_threads", threads, "-out", out_tsv])


def _best_tblastn_coords(tblastn_tsv: Path, query_len: int) -> tuple[int, int, int] | None:
    """Best tblastn format-6 hit → (start0, end0, strand).

    Extends hit by (qstart-1)*3 at 5' and (query_len-qend)*3 at 3' to recover
    unaligned protein termini. Returns 0-based half-open coordinates.
    """
    best_score = -1.0
    best: tuple[int, int, int, int] | None = None
    try:
        with open(tblastn_tsv) as fh:
            for line in fh:
                if not line.strip() or line.startswith('#'):
                    continue
                parts = line.split('\t')
                if len(parts) < 12:
                    continue
                qstart = int(parts[6])
                qend   = int(parts[7])
                sstart = int(parts[8])
                send   = int(parts[9])
                score  = float(parts[11])
                if score > best_score:
                    best_score = score
                    best = (sstart, send, qstart, qend)
    except (FileNotFoundError, ValueError):
        return None
    if best is None:
        return None

    sstart, send, qstart, qend = best
    ext_5prime = (qstart - 1) * 3
    ext_3prime = (query_len - qend) * 3

    if sstart <= send:
        start0 = sstart - 1 - ext_5prime
        end0   = send + ext_3prime
    else:
        start0 = send - 1 - ext_3prime
        end0   = sstart + ext_5prime
    return max(0, start0), end0, (1 if sstart <= send else -1)


# Anchoring a gene by its reference protein takes two thresholds, not one.
#
# The e-value scales with query length, so 1e-5 is too strict for a short
# protein: in the stingless bee assembly the true ATP8 locus (52 aa) hits at
# 3.16e-05 and was left out, which sent the gene to
# REJECTED_NO_ANCHOR_IN_ASSEMBLY with the right coordinates in hand. Hence 1e-3.
#
# Loosened like that, the e-value alone would stop being the guard against a
# splice at a locus that does not exist, and coverage takes over that role: the
# hit has to represent the gene, not just any piece of it. Measured on the
# stingless bee case, at both extremes — the gene that anchors with the least
# coverage today is COX1, at 43.1% (aa 283-506 of 520), the true ATP8 covers
# 38.5% (20 of 52), and the best ND2 hit, whose locus does not exist in that
# assembly, covers 2.8% (9 of 327). The 15% floor sits 5x above the noise and
# 2.5x below the weakest real gene, with room on both sides for a more divergent
# gene in another taxon.
ANCHOR_TBLASTN_EVALUE = 1e-3
ANCHOR_MIN_COV        = 0.15


def best_hit_coverage(tblastn_tsv: Path, query_len: int) -> float:
    """Fraction of the reference protein covered by the best hit, by bitscore.

    Companion to _best_tblastn_coords: that one returns where the hit lands, this
    one says how much of the protein it represents. It is the criterion that lets
    the e-value be loosened without loosening safety — see _ANCHOR_MIN_COV in
    local_consensus.
    """
    best_score, cov = -1.0, 0.0
    try:
        with open(tblastn_tsv) as fh:
            for line in fh:
                parts = line.split("\t")
                if len(parts) < 12:
                    continue
                score = float(parts[11])
                if score > best_score:
                    best_score = score
                    cov = (int(parts[7]) - int(parts[6]) + 1) / max(query_len, 1)
    except (FileNotFoundError, ValueError):
        return 0.0
    return cov


# Features that may limit the extrapolation of a span. RNA only: the neighbouring
# tRNA and rRNA are annotated by another method (MiTFi, not the CDS annotator), so
# they are independent evidence. A neighbouring CDS does not count — it comes from
# the same annotator, and CDS overlap is the canonical metazoan arrangement
# (ATP8/ATP6, ND4L/ND4).
_RNA_LIMIT_TYPES = ("tRNA", "rRNA")

# Minimum fraction of the span that has to remain after the clamp. An RNA predicted
# **inside** the region the gene still has to occupy is not a boundary, it is a
# spurious prediction — and long extrapolation is exactly where that happens,
# because a short hit means a poorly determined span. Measured over the 11 anurans
# and the stingless bee contig, the 15 times the clamp fires fall into two groups,
# with a gap of 0.475 between them:
#
#   0.481  stingless bee COX1 — the spurious 54 nt tRNA-Trp documented inside
#          COX1, in an 810 nt extrapolation (span 1560 → 750)
#   0.956  anuran ND4L (6x, clamp of 12-13 nt)
#   0.988  anuran ND6 (6x, clamp of 5-6 nt)
#   0.997  ND3 and COX2 (clamp of 1-2 nt)
#
# The floor sits in the middle of the gap. Without it the COX1 clamp took 810 nt
# off the span.
_RNA_CLAMP_MIN_SPAN_FRAC = 0.90


def best_hit_aligned_span(tblastn_tsv: Path) -> tuple[int, int] | None:
    """Genomic extent of the best HSP, without extension, 0-based half-open.

    Companion to _best_tblastn_coords: that one projects the whole reference
    protein onto the molecule, this one says how much of the projection is actually
    aligned. The difference between the two is extrapolation.
    """
    best_score, best = -1.0, None
    try:
        with open(tblastn_tsv) as fh:
            for line in fh:
                parts = line.split("\t")
                if len(parts) < 12:
                    continue
                score = float(parts[11])
                if score > best_score:
                    best_score = score
                    a, b = int(parts[8]), int(parts[9])
                    best = (min(a, b) - 1, max(a, b))
    except (FileNotFoundError, ValueError):
        return None
    return best


def clamp_span_to_rna(span: tuple[int, int, int], tblastn_tsv: Path, record):
    """Take the **extrapolated** part of the span off a neighbouring tRNA/rRNA boundary.

    The span from `_best_tblastn_coords` is the reference protein projected onto
    this molecule: the aligned HSP plus `ext_5prime`/`ext_3prime`, which complete
    the termini tblastn did not align. The two halves do not weigh the same. The
    HSP is a measurement; the extrapolation is an inference, and an inference
    yields to a neighbour annotated by another method. So only the extrapolation is
    clamped, and never past the start of the aligned stretch — aligned sequence
    does not move.

    Measured on the 11 anuran mitogenomes, the clamp acts on 6 genes, all ND4L, in
    four genera, with an identical signature: the reference protein has 5 more
    codons at the 5' end, `ext_5prime` projects those 15 nt backwards and lands
    **12 to 13 nt inside tRNA-Arg**, while the annotation stops 2 to 3 nt after it.
    The 3' end of both candidates is identical (against ND4, the canonical
    overlap). In those 6 the annotated boundary is the one the neighbour
    corroborates, and without the clamp the repair overwrites it.

    It is the mirror of the anuran ND1, where the 27 to 36 nt extrapolation lands
    1 nt **after** tRNA-Leu2 in 10 of 10 samples and it is the annotation that
    leaves a gap. There is nothing to clamp there — the neighbour corroborates the
    hit —, and that correct call is preserved by construction.

    The clamp is refused when it would shorten the span below
    `_RNA_CLAMP_MIN_SPAN_FRAC` — see the measurement there: an RNA predicted where
    the gene still has to fit is a spurious prediction, not a boundary.

    Returns (start0, end0, strand, clamp_lo_nt, clamp_hi_nt); the last two are how
    far each genomic end moved, 0 when there was no clamp.
    """
    start0, end0, strand = span
    aligned = best_hit_aligned_span(tblastn_tsv)
    if aligned is None:
        return start0, end0, strand, 0, 0
    a_lo, a_hi = aligned
    original = end0 - start0
    clamp_lo = clamp_hi = 0

    if start0 < a_lo:
        ends = [int(f.location.end) for f in record.features
                if f.type in _RNA_LIMIT_TYPES
                and start0 < int(f.location.end) <= a_lo]
        if ends:
            clamp_lo = max(ends) - start0
            start0 = max(ends)
    if end0 > a_hi:
        starts = [int(f.location.start) for f in record.features
                  if f.type in _RNA_LIMIT_TYPES
                  and a_hi <= int(f.location.start) < end0]
        if starts:
            clamp_hi = end0 - min(starts)
            end0 = min(starts)

    if original and (end0 - start0) < _RNA_CLAMP_MIN_SPAN_FRAC * original:
        return span[0], span[1], strand, 0, 0
    return start0, end0, strand, clamp_lo, clamp_hi


def tblastn_cds_span(prot_aa: str, genome_fa: Path, genetic_code: int,
                     out_tsv: Path, evalue: float) -> tuple[int, int, int] | None:
    """Span the reference protein occupies on the molecule, from tblastn.

    Returns (start0, end0, strand), 0-based half-open, or None when the protein
    does not hit the molecule. The span covers the protein only: the reference
    protein goes to tblastn without its terminal stop, so it ends one codon short
    of a CDS annotated with the stop codon. Pass the result through
    stop_adjusted_span before comparing it with an annotation.
    """
    prot_aa = prot_aa.rstrip("*")
    prot_fa = out_tsv.parent / f"{out_tsv.stem}_query.fa"
    prot_fa.write_text(f">query\n{prot_aa}\n")
    # threads=1: tblastn ignores -num_threads when -subject is given.
    _run_tblastn(prot_fa, genome_fa, genetic_code, out_tsv, 1, evalue)
    return _best_tblastn_coords(out_tsv, len(prot_aa))


def _is_stop(codon: str, genetic_code: int) -> bool:
    if len(codon) != 3:
        return False
    try:
        return str(Seq(codon).translate(table=genetic_code)) == "*"
    except Exception:
        return False


# Truncated stops completed by polyadenylation of the mRNA: the gene ends in T or
# TA and the next gene starts right there. tRNA punctuation cuts the transcript
# at the tRNA boundary and the poly(A) tail supplies the rest of the TAA.
PARTIAL_STOPS = ("T", "TA")
INCOMPLETE_STOP_NOTE = "TAA stop codon is completed by the addition of 3' A residues to the mRNA"


def coding_nt(feat, seq) -> str:
    """A CDS from its first codon (/codon_start), 5'→3', upper case."""
    return str(feat.extract(seq)).upper()[int(feat.qualifiers.get("codon_start", [1])[0]) - 1:]


def cds_table(feat, default: int) -> int:
    """The genetic code a CDS declares (/transl_table), else *default*."""
    return int(feat.qualifiers.get("transl_table", [default])[0])


def incomplete_stop(record, feat, genetic_code: int) -> str | None:
    """The truncated stop (T or TA) a CDS ends in, or None.

    Recognised only when the frame before it carries no stop at all and another
    feature starts exactly where the CDS ends. Both conditions matter: a gene
    truncated by a frameshift can end in T too, but it does not end flush against
    the next gene with a clean frame. In a fish COX2 the reference
    ends in that T, right before tRNA-Lys, while the annotator read on 14 nt into
    the tRNA to reach a full TAA.
    """
    nt = coding_nt(feat, record.seq)
    r = len(nt) % 3
    if r == 0 or nt[-r:] not in PARTIAL_STOPS:
        return None
    try:
        if "*" in str(Seq(nt[:-r]).translate(table=genetic_code)):
            return None
    except Exception:
        return None
    s0, e0 = int(feat.location.start), int(feat.location.end)
    minus = feat.location.strand == -1
    for f in record.features:
        if f is feat or f.type not in ("CDS", "tRNA", "rRNA"):
            continue
        if (int(f.location.end) == s0) if minus else (int(f.location.start) == e0):
            return nt[-r:]
    return None


def annotation_excludes_stop(feat, record, genetic_code: int) -> bool:
    """Whether this CDS feature deliberately leaves its terminal stop codon out.

    Two things look alike from the feature alone: an annotation that stops at the
    last amino acid by convention, and one that is simply truncated. They are
    told apart by what comes next — a convention-trimmed CDS is followed
    immediately by an in-frame stop codon, a truncated one is not. Getting this
    wrong costs sensitivity exactly where it matters: treating a gene truncated
    by 30 nt as convention-trimmed reports the deviation as 27.
    """
    nt = coding_nt(feat, record.seq)
    nt = nt[: (len(nt) // 3) * 3]
    if not nt:
        return False
    try:
        if str(Seq(nt).translate(table=genetic_code)).endswith("*"):
            return False          # already carries the stop
    except Exception:
        return False
    s0, e0 = int(feat.location.start), int(feat.location.end)
    if (feat.location.strand or 1) == 1:
        nxt = str(record.seq[e0:e0 + 3]).upper()
    else:
        nxt = str(record.seq[max(0, s0 - 3):s0].reverse_complement()).upper()
    return _is_stop(nxt, genetic_code)


def stop_adjusted_span(span: tuple[int, int, int], feat, record,
                       genetic_code: int) -> tuple[int, int, int]:
    """A tblastn span put on the same footing as the annotation it is compared to.

    The reference protein goes to tblastn without its terminal stop, so the span
    covers the protein only while a CDS annotated with the stop runs one codon
    further. Whether a feature includes that codon is an annotation convention,
    not biology, and both conventions are common: the manual curation of
    stingless bee includes it in 9 of 13 CDS, the NCBI references do too, and 73 of
    the 130 CDS across 10 anuran mitogenomes do not. Adding the codon
    unconditionally made every gene annotated without it look 3 nt off — 42 of 92
    flagged boundaries, with the signature delta_start=0 / delta_end=+3.

    So the codon is added unless this annotation deliberately leaves it out, in
    which case the comparison is protein against protein. A truncated annotation
    is not deliberate and still gets the codon, so the deviation it reports stays
    the full distance to the complete gene.
    """
    start0, end0, strand = span
    if not annotation_excludes_stop(feat, record, genetic_code):
        if strand == 1:
            end0 += 3
        else:
            start0 -= 3
    return max(0, start0), end0, strand
