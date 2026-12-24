"""Positions where the reads split between two bases, over the whole molecule.

The reads show the mixture, not its cause: heteroplasmy, a nuclear copy (NUMT),
more than one individual or contamination. So the sites are reported under a
neutral name, none is resolved here, and the ones whose reads look misplaced or
wrong are kept apart as suspect, with the reason.
"""
from __future__ import annotations

import zlib
from collections import Counter
from itertools import islice
from math import comb
from pathlib import Path

import numpy as np
import pysam
from Bio import Align
from Bio.Data.IUPACData import ambiguous_dna_values
from Bio.Seq import Seq

from .io import feature_name
from .utils import cds_table, coding_nt

# A column has two bases when the second one is carried by this fraction of the reads
# and this many of them, and the two together are nearly all there is. V. berus (HiFi
# and ONT) has ~40% of whole-circle mt reads with ATP8 144 A and ND1 561 C, linked
# read by read, no non-mt flank in any of them.
MIN_MINOR_FRAC = 0.20
MIN_TOP2_FRAC = 0.90
MIN_MINOR_READS = 3
MIN_BASE_QUALITY = 20
# Reads beyond this mean depth are left out: they add minutes and memory (a stingless
# bee set has 69,449 HiFi alignments on 19.5 kb), not precision on a fraction of 20%.
MAX_DEPTH = 2000

# What sets a suspect site apart. Measured on 18 frog runs (Illumina), V. berus (ONT)
# and B. terrestris (HiFi, a known divergent copy): at the sites checked by hand the
# reads of the two bases differ from the molecule by the same amount, within 0.7
# points; reads placed wrong or full of errors differ by 1 to 10. The limits were set
# on these same data.
MAX_DIVERGENCE_GAP_PP = 1.0
MAX_CLIPPED_GAP = 0.5
STRAND_P = 0.01
CLIP_NT = 10
REPEAT_KMER = 31
REPEAT_WINDOW_NT = 150

_ACGT = "ACGT"
_COMPLEMENT = str.maketrans("ACGT", "TGCA")


def is_two_base(top: int, minor: int, total: int) -> bool:
    return (minor >= MIN_MINOR_READS and minor / total >= MIN_MINOR_FRAC
            and (top + minor) / total >= MIN_TOP2_FRAC)


def _fisher(a: int, b: int, c: int, d: int) -> float:
    """Two-sided Fisher exact test of [[a, b], [c, d]]."""
    n1, n2, k = a + b, c + d, a + c
    ways = [comb(n1, x) * comb(n2, k - x) for x in range(max(0, k - n2), min(k, n1) + 1)]
    seen = comb(n1, a) * comb(n2, c)
    return sum(w for w in ways if w <= seen) / comb(n1 + n2, k)


def _repeated(seq: str, circular: bool) -> np.ndarray:
    """True where a k-mer that occurs elsewhere in the molecule, on either strand, starts."""
    s = seq + seq[:REPEAT_KMER - 1] if circular else seq
    kmers = [s[i:i + REPEAT_KMER] for i in range(len(s) - REPEAT_KMER + 1)]
    seen = Counter(kmers)
    out = np.zeros(len(seq), bool)
    for i, k in enumerate(kmers):
        if set(k) <= set(_ACGT):
            out[i] = seen[k] + seen.get(k[::-1].translate(_COMPLEMENT), 0) > 1
    return out


def _aligned_bases(read, codes: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """(reference positions, base codes) of a read's aligned bases of enough quality."""
    q = codes[np.frombuffer(read.query_sequence.encode(), np.uint8)]
    if read.query_qualities is not None:
        q = np.where(np.asarray(read.query_qualities) < MIN_BASE_QUALITY, 4, q)
    ref, base, r, p = [], [], read.reference_start, 0
    for op, n in read.cigartuples:
        if op in (0, 7, 8):
            ref.append(np.arange(r, r + n, dtype=np.int32))
            base.append(q[p:p + n])
            r, p = r + n, p + n
        elif op in (1, 4):
            p += n
        elif op in (2, 3):
            r += n
    ref, base = np.concatenate(ref), np.concatenate(base)
    keep = base < 4
    return ref[keep], base[keep]


def scan(bam_path: Path, record, cut: int, circular: bool, min_depth: int,
         genetic_code: int) -> tuple[list[dict], int, float]:
    """(sites, positions with min_depth reads or more, fraction of the reads used).

    The BAM holds the primary alignments to the record cut at *cut* (see
    _terminal_stop_check). Positions are 1-based in the record and bases on its plus
    strand. A read pair is one molecule and counts once in the base counts; the
    strands are counted per alignment.
    """
    full = str(record.seq).upper()
    n = len(full)
    seq = full[cut:] + full[:cut]
    codes = np.full(256, 4, np.int8)
    for i, b in enumerate(_ACGT):
        codes[ord(b)] = codes[ord(b.lower())] = i

    counts = np.zeros((n, 4), int)
    strands = np.zeros((n, 4, 2), int)
    reads, mates = [], {}
    with pysam.AlignmentFile(str(bam_path), "rb") as bam:
        kept = _kept_fraction(bam, n)
        for a in bam.fetch("molecule"):
            # By name, so that a pair stays together and every run takes the same reads.
            if zlib.crc32(a.query_name.encode()) >= kept * 2 ** 32:
                continue
            ref, base = _aligned_bases(a, codes)
            np.add.at(strands, (ref, base, int(a.is_reverse)), 1)
            if a.is_paired:
                if a.query_name in mates:
                    keep = ~np.isin(ref, mates.pop(a.query_name))
                    ref, base = ref[keep], base[keep]
                else:
                    mates[a.query_name] = ref
            np.add.at(counts, (ref, base), 1)
            clip = max((k for op, k in a.cigartuples if op in (4, 5)), default=0)
            reads.append((ref, base, 100 * a.get_tag("NM") / a.query_alignment_length,
                          clip >= CLIP_NT))

    total = counts.sum(axis=1)
    order = np.argsort(-counts, axis=1, kind="stable")
    hits = [int(p) for p in np.flatnonzero(total >= min_depth)
            if is_two_base(counts[p, order[p, 0]], counts[p, order[p, 1]], total[p])]
    # (divergence, clipped) of the reads of each base at each site
    carriers = {p: ([], []) for p in hits}
    for ref, base, divergence, clipped in reads:
        for j in np.flatnonzero(np.isin(ref, hits)):
            p = int(ref[j])
            for side in (0, 1):
                if base[j] == order[p, side]:
                    carriers[p][side].append((divergence, clipped))

    repeated = _repeated(seq, circular) if hits else None
    sites = []
    for p in hits:
        top, minor = order[p, 0], order[p, 1]
        (div_top, clip_top), (div_minor, clip_minor) = (
            (float(np.median([d for d, _ in c])), float(np.mean([k for _, k in c])))
            for c in carriers[p])
        fwd_rev = [[int(x) for x in strands[p, b]] for b in (top, minor)]
        reasons = []
        if min(fwd_rev[1]) == 0 and _fisher(*fwd_rev[0], *fwd_rev[1]) < STRAND_P:
            reasons.append("one_strand")
        if abs(div_top - div_minor) > MAX_DIVERGENCE_GAP_PP:
            reasons.append("divergent_reads")
        if abs(clip_top - clip_minor) > MAX_CLIPPED_GAP:
            reasons.append("clipped_reads")
        if repeated[max(0, p - REPEAT_WINDOW_NT):
                    p + REPEAT_WINDOW_NT - REPEAT_KMER + 1].any():
            reasons.append("repeat")
        pos0 = (p + cut) % n
        b_top, b_minor = _ACGT[top], _ACGT[minor]
        sites.append({
            "position": pos0 + 1,
            "input_base": full[pos0],
            "major_base": b_top, "major_reads": int(counts[p, top]),
            "minor_base": b_minor, "minor_reads": int(counts[p, minor]),
            "minor_fraction": round(float(counts[p, minor] / total[p]), 3),
            "major_strands": fwd_rev[0], "minor_strands": fwd_rev[1],
            "major_divergence_pct": round(div_top, 2),
            "minor_divergence_pct": round(div_minor, 2),
            "major_clipped_fraction": round(clip_top, 2),
            "minor_clipped_fraction": round(clip_minor, 2),
            "suspect": reasons,
            "features": _features_at(record, full, pos0, b_top, b_minor, genetic_code),
        })
    return sorted(sites, key=lambda s: s["position"]), int((total >= min_depth).sum()), kept


def _kept_fraction(bam, n: int) -> float:
    """The fraction of the reads that gives MAX_DEPTH, from the first 1,000 lengths."""
    lengths = [a.query_alignment_length for a in islice(bam.fetch("molecule"), 1000)]
    if not lengths:
        return 1.0
    return min(1.0, MAX_DEPTH * n * len(lengths) / (bam.mapped * sum(lengths)))


def _features_at(record, full: str, pos0: int, major: str, minor: str,
                 genetic_code: int) -> list[dict]:
    """The genes over a position and, in a CDS, the residue each base gives."""
    out = []
    for f in record.features:
        if f.type not in ("CDS", "tRNA", "rRNA") or pos0 not in f.location:
            continue
        entry = {"gene": feature_name(f), "type": f.type}
        if f.type == "CDS":
            skipped = int(f.qualifiers.get("codon_start", [1])[0]) - 1
            i = list(f.location).index(pos0) - skipped
            if i >= 0:
                aa = []
                for b in (major, minor):
                    cds = coding_nt(f, Seq(full[:pos0] + b + full[pos0 + 1:]))
                    codon = cds[i // 3 * 3:i // 3 * 3 + 3]
                    aa.append(str(Seq(codon).translate(table=cds_table(f, genetic_code)))
                              if len(codon) == 3 else "?")
                entry.update(codon=i // 3 + 1, major_aa=aa[0], minor_aa=aa[1])
        out.append(entry)
    return out


def site_id(site: dict) -> str:
    """What local_consensus.approved_two_base_sites lists: position and base written."""
    return f"{site['position']}{site['candidate_base']}"


def in_candidate(sites: list[dict], span: str, start0: int, cand: str,
                 approved: set[str]) -> tuple[list[dict], str]:
    """What a candidate does to the sites under its splice, and the bases to write.

    *span* is the input molecule from start0 on and *cand* the candidate, both on the
    plus strand. Where the input has an ambiguity code that covers both bases of a
    site that is not suspect, the code stays unless the site was approved: choosing
    one would drop a variant the reads show. Returns the sites, each with
    candidate_base and written_base, and the sequence to write.
    """
    under = [s for s in sites if start0 < s["position"] <= start0 + len(span)]
    if not under:
        return [], cand
    aligner = Align.PairwiseAligner(mode="global", match_score=2, mismatch_score=-1,
                                    open_gap_score=-5, extend_gap_score=-1)
    blocks = list(zip(*aligner.align(span, cand)[0].aligned))
    out, written = [], list(cand)
    for s in under:
        i = s["position"] - 1 - start0
        j = next((int(q0 + i - t0) for (t0, t1), (q0, _) in blocks if t0 <= i < t1), None)
        if j is None:
            continue
        site = {**s, "candidate_base": cand[j]}
        code = s["input_base"]
        keeps = (code not in _ACGT + "N" and not s["suspect"]
                 and {s["major_base"], s["minor_base"]} <= set(ambiguous_dna_values[code]))
        if keeps and site_id(site) not in approved:
            written[j] = code
        out.append({**site, "written_base": written[j]})
    return out, "".join(written)
