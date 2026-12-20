from __future__ import annotations

import csv
import re
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

from Bio import SeqIO
from Bio.Data import CodonTable
from Bio.SeqFeature import FeatureLocation, SeqFeature

from .io import feature_name, infer_format
from .utils import (INCOMPLETE_STOP_NOTE, PARTIAL_STOPS, coding_nt, ensure_dir,
                    incomplete_stop, safe_get)


_VALID_GB_DIVISIONS = {
    "BCT", "CON", "ENV", "EST", "GSS", "HTC", "HTG", "INV", "MAM", "PAT",
    "PHG", "PLN", "PRI", "ROD", "STS", "SYN", "TSA", "UNA", "VRL", "VRT",
}


def detect_at_rich_region(
    seq: str,
    window_size: int,
    min_at_pct: float,
    min_region_len: int,
    circular: bool = True,
) -> Optional[Dict[str, Any]]:
    """Find the most AT-rich contiguous region with a sliding window; it wraps
    around the origin only when the molecule is circular."""
    seq = seq.upper()
    n = len(seq)
    if n == 0:
        return None
    window_size = max(1, min(window_size, n))
    if min_region_len <= 0:
        min_region_len = window_size

    padded = seq + seq[: window_size - 1] if circular else seq
    # Linear: the last window starts at n - window_size; no window crosses the end.
    n_windows = n if circular else n - window_size + 1
    mask = [False] * n

    at_count = sum(1 for b in padded[:window_size] if b in {"A", "T"})
    if (at_count / window_size) * 100 >= min_at_pct:
        mask[0] = True
    for i in range(1, n_windows):
        if padded[i - 1] in {"A", "T"}:
            at_count -= 1
        if padded[i + window_size - 1] in {"A", "T"}:
            at_count += 1
        if (at_count / window_size) * 100 >= min_at_pct:
            mask[i] = True

    intervals: List[Tuple[int, int]] = []
    in_run = False
    start = 0
    for i, flagged in enumerate(mask):
        if flagged and not in_run:
            start = i
            in_run = True
        elif not flagged and in_run:
            intervals.append((start, i - 1))
            in_run = False
    if in_run:
        intervals.append((start, n - 1))
    # The runs above are window starts. The region is made of the bases those
    # windows cover, cut back to its highest-scoring stretch (A/T up, G/C down, by
    # min_at_pct), which puts each boundary on a base and not on a window.
    covered: List[List[int]] = []
    for s, e in intervals:
        e += window_size - 1
        if covered and s <= covered[-1][1] + 1:
            covered[-1][1] = max(covered[-1][1], e)
        else:
            covered.append([s, e])
    if circular and len(covered) > 1 and covered[-1][1] - n >= covered[0][0] - 1:
        first = covered.pop(0)
        covered[-1][1] = max(covered[-1][1], first[1] + n)

    p = min_at_pct / 100
    candidates: List[Dict[str, Any]] = []
    for s, e in covered:
        stretch = (seq * 3)[s:s + min(e - s + 1, n)]
        best_score, lo, hi, score, begin = 0.0, 0, -1, 0.0, 0
        for k, base in enumerate(stretch):
            if score <= 0:
                score, begin = 0.0, k
            score += (1 - p) if base in "AT" else -p
            if score > best_score or (score == best_score and k - begin > hi - lo):
                best_score, lo, hi = score, begin, k
        length = hi - lo + 1
        if length < min_region_len:
            continue
        region_seq = stretch[lo:hi + 1]
        at_pct = sum(1 for b in region_seq if b in {"A", "T"}) / length * 100
        start0 = (s + lo) % n
        candidates.append({
            "start": start0 + 1,
            "end": (start0 + length - 1) % n + 1,
            "length": length,
            "at_percent": round(at_pct, 3),
            "wraps_around_origin": "yes" if start0 + length > n else "no",
            "_score": (at_pct, length),
        })

    if not candidates:
        return None
    candidates.sort(key=lambda x: x["_score"], reverse=True)
    best = candidates[0]
    del best["_score"]
    return best


def _span(location, n: int) -> Tuple[int, int, int]:
    """1-based start, end and length of a feature. Across the origin of a molecule of
    n bp, start > end: location.start and .end would give the whole molecule."""
    # Biopython keeps the parts of a minus-strand join from 3' to 5' of the molecule.
    parts = location.parts[::-1] if location.strand == -1 else location.parts
    if len(parts) > 1 and any(p.start == 0 for p in parts) and any(p.end == n for p in parts):
        return int(parts[0].start) + 1, int(parts[-1].end), len(location)
    start, end = int(location.start) + 1, int(location.end)
    return start, end, end - start + 1


def _feature_inventory(record) -> List[Dict[str, Any]]:
    rows = []
    for feat in record.features:
        start, end, length = _span(feat.location, len(record.seq))
        strand = int(feat.location.strand or 0)
        gene = ";".join(feat.qualifiers.get("gene", [])) or "."
        product = ";".join(feat.qualifiers.get("product", [])) or "."
        notes = ";".join(feat.qualifiers.get("note", [])) or "."
        rows.append({
            "feature_type": feat.type,
            "gene": gene,
            "product": product,
            "start": start,
            "end": end,
            "strand": strand,
            "length_nt": length,
            "qualifiers_summary": notes,
        })
    return rows


def _cds_translation(feat, seq, table: int) -> str:
    """/translation in the GenBank convention: the first codon is Met if it is a
    start codon of the table, the final stop is left out; an internal stop stays as
    '*', in plain sight.

    An incomplete final codon (a T/TA stop completed by polyadenylation, which
    carries /transl_except TERM) is not translated, which is what the convention
    asks for it.
    """
    nt = feat.extract(seq)[int(feat.qualifiers.get("codon_start", ["1"])[0]) - 1:]
    nt = nt[: len(nt) // 3 * 3]
    aa = str(nt.translate(table=table))
    if str(nt[:3]).upper() in CodonTable.unambiguous_dna_by_id[table].start_codons:
        aa = "M" + aa[1:]
    return aa[:-1] if aa.endswith("*") else aa


def _write_tsv(path: Path, rows: List[Dict[str, Any]], fieldnames: List[str]) -> None:
    ensure_dir(path.parent)
    with open(path, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def run_final_molecule_preparation(
    config: dict,
    input_gb: Path,
    outdir: Path,
    organism: Optional[str] = None,
    topology: Optional[str] = None,
    expected_length: Optional[int] = None,
    at_window_size: int = 500,
    at_min_pct: float = 85.0,
    at_min_len: int = 500,
) -> Path:
    ensure_dir(outdir)

    # genetic_code: required — silent fallback would produce wrong translations for non-invertebrates
    tt = safe_get(config, ["project", "genetic_code"], None)
    if tt is None:
        raise KeyError(
            "project.genetic_code is required in config.yaml "
            "(e.g. genetic_code: 5 for invertebrate mitochondria, 2 for vertebrate)"
        )
    tt = int(tt)

    # gb_division: required — INV/VRT/PLN differ and affect the GenBank LOCUS line
    gb_division = safe_get(config, ["project", "gb_division"], None)
    if gb_division is None:
        raise KeyError(
            "project.gb_division is required in config.yaml "
            f"(e.g. gb_division: INV for invertebrates, VRT for vertebrates). "
            f"Known values: {', '.join(sorted(_VALID_GB_DIVISIONS))}"
        )
    gb_division = str(gb_division).upper()
    if gb_division not in _VALID_GB_DIVISIONS:
        raise ValueError(
            f"project.gb_division {gb_division!r} is not a recognised GenBank division. "
            f"Known values: {', '.join(sorted(_VALID_GB_DIVISIONS))}"
        )

    if not input_gb.exists():
        raise FileNotFoundError(f"Input GenBank not found: {input_gb}")
    fmt = infer_format(input_gb)
    record = SeqIO.read(str(input_gb), fmt)

    if topology is None:
        topology = str(safe_get(config, ["project", "topology"], "circular"))

    if not organism:
        for keys in (["project", "organism"], ["organism"], ["sample_name"]):
            v = safe_get(config, keys, None)
            if v:
                organism = str(v)
                break
    if not organism:
        organism = "Unknown organism"

    # 2. Set GenBank LOCUS metadata
    record.annotations["topology"] = topology
    record.annotations["molecule_type"] = "DNA"
    record.annotations["data_file_division"] = gb_division
    record.annotations.setdefault("keywords", ["."])

    # 3. Recreate source feature spanning the full sequence
    source_feat = SeqFeature(
        location=FeatureLocation(0, len(record.seq), strand=1),
        type="source",
        qualifiers={
            "organism": [organism],
            "organelle": ["mitochondrion"],
            "mol_type": ["genomic DNA"],
        },
    )

    # 4. Inject transl_table into all CDS features, recompute /translation from the
    # final sequence and make the gene feature follow its CDS. Etapas anteriores
    # Earlier steps (refinement, the local_consensus splice, including its side
    # effect on an overlapping neighbour) change the CDS and leave the annotator's
    # /translation and gene behind.
    non_source = [f for f in record.features if f.type != "source"]
    cds_by_gene: Dict[str, List[SeqFeature]] = {}
    for feat in non_source:
        if feat.type == "CDS":
            feat.qualifiers["transl_table"] = [str(tt)]
            # Truncated stop: GenBank asks for /transl_except with aa:TERM over the
            # T or TA, plus the standard note. Done here, after rotation, because
            # /transl_except carries coordinates that rotation does not remap.
            partial = incomplete_stop(record, feat, int(tt))
            # /transl_except carries coordinates that neither the splice nor the
            # rotation remaps: the TERM ones are rewritten here (or dropped), and
            # any other is kept only while it still points inside the CDS.
            old = feat.qualifiers.pop("transl_except", [])
            nt = coding_nt(feat, record.seq)
            tail = nt[len(nt) - len(nt) % 3:]
            if not partial and tail in PARTIAL_STOPS and any("aa:TERM" in x for x in old):
                partial = tail
            for x in old:
                if "aa:TERM" in x:
                    continue
                pos = [int(n) for n in re.findall(r"\d+", x.split(",aa:")[0])]
                if pos and all(any(p.start < n <= p.end for p in feat.location.parts)
                               for n in pos):
                    feat.qualifiers.setdefault("transl_except", []).append(x)
                else:
                    print(f"      WARNING: {feature_name(feat)}: /transl_except {x} is "
                          f"outside the CDS and was removed; review it")
            notes = feat.qualifiers.get("note", [])
            if not partial and INCOMPLETE_STOP_NOTE in notes:
                notes.remove(INCOMPLETE_STOP_NOTE)
            if partial:
                s1, e1 = int(feat.location.start) + 1, int(feat.location.end)
                if feat.location.strand == -1:
                    a, b = s1, s1 + len(partial) - 1
                    pos = f"complement({a}..{b})" if b > a else f"complement({a})"
                else:
                    a, b = e1 - len(partial) + 1, e1
                    pos = f"{a}..{b}" if b > a else f"{a}"
                feat.qualifiers.setdefault("transl_except", []).append(
                    f"(pos:{pos},aa:TERM)")
                notes = feat.qualifiers.setdefault("note", [])
                if INCOMPLETE_STOP_NOTE not in notes:
                    notes.append(INCOMPLETE_STOP_NOTE)
            feat.qualifiers["translation"] = [_cds_translation(feat, record.seq, tt)]
            for g in feat.qualifiers.get("gene", []):
                cds_by_gene.setdefault(g, []).append(feat)
    for feat in non_source:
        if feat.type == "gene":
            cds = [c for g in feat.qualifiers.get("gene", []) for c in cds_by_gene.get(g, [])]
            # A repeated name (copy, NUMT) does not say which CDS is this gene's: leave it.
            if len(cds) == 1:
                feat.location = cds[0].location

    # 5. Annotate A+T-rich region as misc_feature.
    # If refinement already placed one (more accurate: gene-boundary-aware), keep its
    # location and normalise the notes. Only fall back to sliding-window detection when
    # no existing annotation is found.
    _AT_RICH_KEYWORDS = {"at-rich", "at rich", "a+t-rich", "control region"}

    def _is_at_rich_feature(feat) -> bool:
        if feat.type == "D-loop":   # an annotator's control region: keep it, add none
            return True
        if feat.type != "misc_feature":
            return False
        notes = " ".join(feat.qualifiers.get("note", [])).lower()
        return any(kw in notes for kw in _AT_RICH_KEYWORDS)

    existing_at_idx = next(
        (i for i, f in enumerate(non_source) if _is_at_rich_feature(f)), None
    )

    _STANDARD_AT_NOTES = ["A+T-rich control region", "putative mitochondrial control region"]

    if existing_at_idx is not None:
        # Reuse location from refinement; normalise notes to standard wording,
        # but preserve low-confidence notes verbatim — they carry an explicit
        # "requires manual review" warning that must not be silently replaced.
        existing = non_source[existing_at_idx]
        is_low_confidence = any(
            "requires manual review" in n
            for n in existing.qualifiers.get("note", [])
        )
        if not is_low_confidence and existing.type == "misc_feature":
            existing.qualifiers["note"] = _STANDARD_AT_NOTES
        # Never strip the inference qualifier — it is the evidence trail.
        start, end, length = _span(existing.location, len(record.seq))
        region_seq = str(existing.location.extract(record.seq)).upper()
        at_region = {
            "start": start,
            "end": end,
            "length": length,
            "at_percent": round(sum(b in "AT" for b in region_seq) / len(region_seq) * 100, 3),
            "wraps_around_origin": "yes" if start > end else "no",
        }
    else:
        at_region = detect_at_rich_region(str(record.seq), at_window_size, at_min_pct, at_min_len,
                                          circular=topology == "circular")
        if at_region:
            s0 = at_region["start"] - 1
            e0 = at_region["end"]
            if at_region["wraps_around_origin"] == "yes":
                loc = (FeatureLocation(s0, len(record.seq), strand=1)
                       + FeatureLocation(0, e0, strand=1))
            else:
                loc = FeatureLocation(s0, e0, strand=1)
            at_feat = SeqFeature(
                location=loc,
                type="misc_feature",
                qualifiers={"note": _STANDARD_AT_NOTES},
            )
            non_source.append(at_feat)

    record.features = [source_feat] + non_source

    # 6. Write output files
    fasta_out  = outdir / "final_molecule.fasta"
    gb_out     = outdir / "final_molecule.gb"
    inv_out    = outdir / "final_molecule_feature_inventory.tsv"
    at_out     = outdir / "at_rich_region.tsv"
    report_out = outdir / "final_molecule_report.md"

    SeqIO.write(record, str(fasta_out), "fasta")
    SeqIO.write(record, str(gb_out), "genbank")

    inventory = _feature_inventory(record)
    _write_tsv(
        inv_out, inventory,
        ["feature_type", "gene", "product", "start", "end", "strand", "length_nt", "qualifiers_summary"],
    )

    _AT_TSV_FIELDS = ["start", "end", "length", "at_percent", "wraps_around_origin"]
    if at_region:
        at_rows: List[Dict[str, Any]] = [{k: (at_region.get(k) if at_region.get(k) is not None else ".")
                                          for k in _AT_TSV_FIELDS}]
    else:
        at_rows = [{"start": ".", "end": ".", "length": 0, "at_percent": ".",
                    "wraps_around_origin": "no"}]
    _write_tsv(at_out, at_rows, _AT_TSV_FIELDS)

    # 7. Markdown report
    cds_count  = sum(1 for f in record.features if f.type == "CDS")
    rrna_count = sum(1 for f in record.features if f.type == "rRNA")
    trna_count = sum(1 for f in record.features if f.type == "tRNA")

    lines = [
        "# MitoCurator final molecule preparation report\n",
        f"- Input: `{input_gb}` ({fmt})",
        f"- Organism: {organism}",
        f"- Final molecule length: {len(record.seq)} bp",
        f"- Topology: {topology}",
        f"- GenBank division: {gb_division}",
        f"- Genetic code (transl_table): {tt}",
        f"- CDS count: {cds_count}",
        f"- rRNA count: {rrna_count}",
        f"- tRNA count: {trna_count}",
        f"- Total features: {len(record.features)}",
    ]
    if expected_length is not None:
        match = "MATCH" if len(record.seq) == int(expected_length) else "MISMATCH"
        lines.append(f"- Expected length: {expected_length} bp -> {match}")
    if at_region:
        at_pct_str = (f", AT={at_region['at_percent']}%"
                      if at_region.get("at_percent") is not None else "")
        lines.extend([
            f"- A+T-rich/control region: {at_region['start']}..{at_region['end']} "
            f"(length={at_region['length']} bp{at_pct_str})",
            f"- Wraps around origin: {at_region['wraps_around_origin']}",
        ])
    else:
        lines.append("- A+T-rich/control region: not detected with configured thresholds")

    lines.extend([
        "",
        "## Interpretation guardrails\n",
        f"- This step prepares a candidate final mitochondrial molecule annotated as {topology} mitochondrial genomic DNA.",
        "- Biological circularity and absence of CNVs are not proven here; coverage and CNV validation are handled separately.",
    ])

    report_out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return gb_out
