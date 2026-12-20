from __future__ import annotations
from pathlib import Path
import datetime
import re
import subprocess

from Bio import SeqIO
from Bio.SeqFeature import SeqFeature, FeatureLocation

_AA_TO_THREE = {
    'A': 'Ala', 'C': 'Cys', 'D': 'Asp', 'E': 'Glu', 'F': 'Phe',
    'G': 'Gly', 'H': 'His', 'I': 'Ile', 'K': 'Lys',
    'L': 'Leu', 'L1': 'Leu', 'L2': 'Leu',
    'M': 'Met', 'N': 'Asn', 'P': 'Pro', 'Q': 'Gln', 'R': 'Arg',
    'S': 'Ser', 'S1': 'Ser', 'S2': 'Ser',
    'T': 'Thr', 'V': 'Val', 'W': 'Trp', 'Y': 'Tyr',
}


# A metazoan mt tRNA is 60 to 90 nt, so an unannotated stretch shorter than this
# cannot hold one. Gaps from here up are rescanned one at a time.
_GAP_RESCAN_MIN_NT = 60

# Flank added to each side of a gap before rescanning, so a tRNA that an
# over-reaching neighbouring annotation partly covers is still whole inside the
# window -- mitochondrial rRNA ends are routinely annotated a few dozen nt into
# the next gene. One tRNA length is enough, and the flank cannot re-find an
# annotated neighbour because a hit counts only when its midpoint falls in the
# gap itself.
_GAP_FLANK_NT = 90

# Nt discounted from each rRNA end when looking for gaps, for the same reason as
# the flank above: the end tends to run into the neighbouring tRNA. A tRNA is ~60 nt.
_RRNA_END_TRIM_NT = 60


def _norm_anticodon(anticodon) -> str:
    """Anticodon comparable between ARWEN and MiTFi: lowercase, T for U."""
    return (anticodon or '').strip().lower().replace('u', 't')


def _parse_mitfi_fasta(output: str) -> list[dict]:
    hits = []
    for line in output.splitlines():
        if not line.startswith('>'):
            continue
        parts = line[1:].split('|')
        if len(parts) < 9:
            continue
        hits.append({
            'seqid':     parts[0],
            'start':     int(parts[1]),    # 1-based
            'end':       int(parts[2]),    # 1-based inclusive
            'score':     float(parts[3]),
            'evalue':    parts[4],
            'anticodon': parts[5],
            'aa':        parts[6],
            'cm':        parts[7],
            'strand':    parts[8].strip(),
        })
    return hits


def _hit_to_feature(hit: dict) -> SeqFeature:
    three = _AA_TO_THREE.get(hit['aa'], hit['aa'])
    product = f"tRNA-{three}"
    strand = 1 if hit['strand'] == 'plus' else -1
    # BioPython FeatureLocation uses 0-based half-open [start, end)
    loc = FeatureLocation(hit['start'] - 1, hit['end'], strand=strand)
    feat = SeqFeature(loc, type='tRNA')
    feat.qualifiers['gene'] = [product]
    feat.qualifiers['product'] = [product]
    feat.qualifiers['note'] = [
        f"MiTFi v0.1; anticodon={hit['anticodon']}; "
        f"score={hit['score']}; evalue={hit['evalue']}; cm={hit['cm']}"
    ]
    return feat


def _trna_is_stop(feat) -> bool:
    """True if this tRNA feature is a tRNA-Stop (ARWEN false positive, anticodon TCA)."""
    product = feat.qualifiers.get('product', [''])[0].lower()
    return 'stop' in product


def _trna_is_artifact(feat) -> bool:
    """True if this tRNA would be flagged TRNA_LENGTH_ARTIFACT by gene_qc (< 50 or > 200 nt)."""
    # len() adds up the parts: end - start of a join() across the origin is the molecule.
    return len(feat.location) < 50 or len(feat.location) > 200


def _feature_score(feat) -> float | None:
    """Numeric score from a tRNA feature's note qualifier (MiTFi hits only)."""
    note = feat.qualifiers.get('note', [''])[0]
    for token in note.split(';'):
        token = token.strip()
        if token.startswith('score='):
            try:
                return float(token.split('=', 1)[1])
            except ValueError:
                return None
    return None


_ARWEN_LINE_RE = re.compile(
    r'mtRNA-\S+\s+(c?)\[(\d+),\s*(\d+)\]\s+\d+\s+\(([A-Za-z]+)\)'
)


def _find_arwen_file(source_gb) -> Path | None:
    """Locate MitoFinder's raw ARWEN output sibling to *source_gb*.

    MitoFinder writes  <run_dir>/<run_name>_arwen/<contig>.arwen
    alongside          <run_dir>/<run_name>_MitoFinder_arwen_Final_Results/<contig>.gb
    The GenBank conversion MitoFinder performs on ARWEN's hits drops the
    anticodon column, so it has to be recovered from this raw file. Returns
    None if it can't be located (e.g. MitoFinder was run with a different
    tRNA finder) — callers must then skip anticodon-aware logic.
    """
    if source_gb is None:
        return None
    source_gb = Path(source_gb)
    run_dir = source_gb.parent.parent
    candidate = run_dir / f"{run_dir.name}_arwen" / f"{source_gb.stem}.arwen"
    return candidate if candidate.exists() else None


def _parse_arwen_file(path: Path) -> dict[tuple[int, int, int], str]:
    """Map (start0, end0, strand) -> lowercase anticodon from ARWEN's raw output.

    Origin-wrapping hits (1-based start > end) are skipped: they can't be
    matched against a linear GenBank feature location, and in practice they
    are already filtered out upstream as TRNA_LENGTH_ARTIFACT.
    """
    lookup: dict[tuple[int, int, int], str] = {}
    for line in path.read_text().splitlines():
        m = _ARWEN_LINE_RE.search(line)
        if not m:
            continue
        minus, start1, end1, anticodon = m.groups()
        start1, end1 = int(start1), int(end1)
        if start1 > end1:
            continue
        strand = -1 if minus == 'c' else 1
        lookup[(start1 - 1, end1, strand)] = anticodon.lower()
    return lookup


def _attach_arwen_anticodons(record, source_gb) -> int:
    """Annotate ARWEN-derived tRNA features in *record* with qualifiers['anticodon'].

    Matches raw ARWEN hits (sibling to *source_gb*) to the tRNA features of
    source_gb by exact (start, end, strand), and those to the features of *record*
    by sequence: record may have been rotated or reverse-complemented since.
    source_gb is therefore the annotator's GenBank, not a later copy. Returns the number of features annotated; a feature
    left unmatched (or if the .arwen file can't be found at all) simply has
    no 'anticodon' qualifier — callers must treat that as "unknown", not
    "no duplicate".
    """
    arwen_file = _find_arwen_file(source_gb)
    if arwen_file is None:
        return 0
    lookup = _parse_arwen_file(arwen_file)
    original = SeqIO.read(str(source_gb), 'genbank')
    by_sequence: dict[str, str] = {}
    for feat in original.features:
        if feat.type != 'tRNA':
            continue
        key = (int(feat.location.start), int(feat.location.end), feat.location.strand)
        if key in lookup:
            by_sequence[str(feat.extract(original.seq)).upper()] = lookup[key]
    n_matched = 0
    for feat in record.features:
        if feat.type != 'tRNA':
            continue
        anticodon = by_sequence.get(str(feat.extract(record.seq)).upper())
        if anticodon:
            feat.qualifiers['anticodon'] = [anticodon]
            n_matched += 1
    return n_matched


def _run_mitfi(fasta_path: Path, mitfi_jar: Path, genetic_code: int,
               raw_out: Path) -> list[dict]:
    """One MiTFi pass over one FASTA, with the raw output kept as evidence."""
    cmd = [
        'java', '-jar', str(mitfi_jar),
        '-fasta', '-top', '-bstrands',
        '-code', str(genetic_code),
        str(fasta_path),
    ]
    result = subprocess.run(
        cmd, cwd=str(mitfi_jar.parent), capture_output=True, text=True, check=True
    )
    raw_out.write_text(result.stdout, encoding='utf-8')
    return _parse_mitfi_fasta(result.stdout)


def _intergenic_gaps(record) -> list[tuple[int, int]]:
    """Unannotated stretches long enough to hold a tRNA, as 0-based half-open spans.

    Overlapping and nested features are merged first, so a tRNA predicted inside
    a CDS does not split the molecule into two spurious gaps.
    """
    spans = []
    for f in record.features:
        if f.type not in ('CDS', 'tRNA', 'rRNA'):
            continue
        a, b = int(f.location.start), int(f.location.end)
        if f.type == 'rRNA':
            # An rRNA end annotated over the neighbouring tRNA hides the gap: in the
            # stingless bee read-backbone rrnL runs 37 nt into trnL1, leaving 29 nt
            # before ND1. With the end discounted, the gap and the tRNA midpoint
            # become visible again.
            a, b = a + _RRNA_END_TRIM_NT, max(a + _RRNA_END_TRIM_NT, b - _RRNA_END_TRIM_NT)
        spans.append((a, b))
    spans.sort()
    merged: list[list[int]] = []
    for a, b in spans:
        if merged and a <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], b)
        else:
            merged.append([a, b])
    return [(b1, a2) for (_, b1), (a2, _) in zip(merged, merged[1:])
            if a2 - b1 >= _GAP_RESCAN_MIN_NT]


def _product_to_aa(product: str) -> str:
    """Extract three-letter amino acid from tRNA product name.

    'tRNA-Phe' → 'Phe', 'tRNA-Leu2' → 'Leu', 'tRNA-Stop' → 'Stop'.
    Returns empty string if product is not a recognisable tRNA name.
    """
    p = product.strip()
    if not p.lower().startswith('trna-'):
        return ''
    return p[5:].rstrip('0123456789')


def apply_mitfi_fallback(
    record,
    mitfi_jar: Path,
    genetic_code: int,
    outdir: Path,
    expected_trna_count: int = 22,
    source_gb=None,
) -> dict:
    """Merge ARWEN and MiTFi tRNA predictions.

    Logic:
    1. Build arwen_valid: keep ARWEN tRNAs that are neither tRNA-Stop nor
       TRNA_LENGTH_ARTIFACT (< 50 or > 200 nt). Remove the rest from the record.
    1b. Deduplicate ARWEN over-predictions: multiple tRNA calls for the same
       amino acid AND same anticodon (recovered from MitoFinder's raw ARWEN
       file, sibling to source_gb) are true duplicates — keep the best-scoring
       one, or the first by position. Amino acid alone is NOT enough to group
       on: Leu and Ser legitimately have two isoacceptor tRNAs each (distinct
       anticodons), so those must never be collapsed. A tRNA whose anticodon
       can't be recovered is left untouched by this step.
    2. Identify amino acids absent from arwen_valid.
    3. Run MiTFi on the whole molecule; add each hit whose amino acid is absent
       from arwen_valid and whose (amino acid, anticodon) pair is not covered
       yet. ARWEN always takes priority over MiTFi for the pairs it covers.
    3b. If the count is still below expected_trna_count, rescan the intergenic
       gaps one at a time -- see the comment at that step for why an isolated
       window finds what the whole-molecule pass misses.
    4. Trigger is unchanged: tRNA-Stop present OR total count < expected_trna_count.

    Returns audit dict with keys: mitfi_triggered, trigger_reason, trnas_before,
    trnas_after, arwen_kept, arwen_removed (list), arwen_deduplicated (dict),
    dedup_skipped_no_anticodon (list), mitfi_added (list), gap_rescan (dict).

    Coverage is keyed on (amino acid, anticodon) throughout, so the second Leu
    or Ser isoacceptor can still be added. Where the anticodon of an already
    annotated tRNA could not be recovered, that amino acid keeps blocking on its
    own -- see the comment at that step.
    """
    _attach_arwen_anticodons(record, source_gb)

    all_trnas = [f for f in record.features if f.type == 'tRNA']
    trnas_before = len(all_trnas)
    has_stop = any(_trna_is_stop(f) for f in all_trnas)
    below_expected = trnas_before < expected_trna_count
    has_artifact = any(_trna_is_artifact(f) for f in all_trnas)
    # The expected number made up with copies of one isoacceptor hides a missing one.
    identities = [(f.qualifiers.get('product', [''])[0], f.qualifiers['anticodon'][0])
                  for f in all_trnas if f.qualifiers.get('anticodon')]
    distinct_short = (len(identities) > len(set(identities))
                      and trnas_before - (len(identities) - len(set(identities)))
                      < expected_trna_count)

    triggered = has_stop or below_expected or has_artifact or distinct_short
    reasons = []
    if has_stop:
        reasons.append('tRNA-Stop (anticodon TCA) detected — ARWEN false positive')
    if below_expected:
        reasons.append(f'tRNA count {trnas_before} < expected {expected_trna_count}')
    if has_artifact:
        reasons.append('tRNA of anomalous length (< 50 or > 200 nt)')
    if distinct_short:
        reasons.append('duplicated isoacceptors leave fewer distinct tRNAs than expected')

    audit: dict = {
        'timestamp':       datetime.datetime.utcnow().isoformat(),
        'step':            'mitfi_trna_fallback',
        'mitfi_triggered': triggered,
        'trigger_reason':  '; '.join(reasons) if reasons else None,
        'trnas_before':    trnas_before,
        'trnas_after':     trnas_before,
        'arwen_kept':      trnas_before,
        'arwen_removed':   [],
        'arwen_deduplicated': {'n': 0, 'amino_acids': [], 'removed': []},
        'dedup_skipped_no_anticodon': [],
        'mitfi_added':     [],
        'gap_rescan':      {'n_gaps': 0, 'min_gap_nt': _GAP_RESCAN_MIN_NT},
    }

    if not triggered:
        return audit

    # ── Step 1: identify ARWEN tRNAs to remove ───────────────────────────────
    arwen_removed_info: list[dict] = []
    flagged: list = []   # the features themselves: a valid tRNA may share the product

    for feat in all_trnas:
        product = feat.qualifiers.get('product', [''])[0]
        if _trna_is_stop(feat):
            flagged.append(feat)
            arwen_removed_info.append({'product': product, 'reason': 'tRNA-Stop'})
        elif _trna_is_artifact(feat):
            flagged.append(feat)
            arwen_removed_info.append({
                'product': product, 'length_nt': len(feat.location),
                'reason': 'TRNA_LENGTH_ARTIFACT',
            })

    # A flagged tRNA and the gene feature over the same stretch, on the same strand.
    spans = {str(f.location) for f in flagged}
    record.features = [f for f in record.features
                       if not (f.type in ('tRNA', 'gene') and str(f.location) in spans)]

    # Amino acids still covered after filtering (arwen_valid)
    arwen_valid_trnas = [f for f in record.features if f.type == 'tRNA']

    # ── Step 1b: deduplicate ARWEN over-predictions — multiple tRNA calls for
    # the SAME amino acid AND SAME anticodon (true duplicates, e.g. tRNA-Leu2
    # x4 all reading anticodon 'taa'). Grouping by amino acid alone would
    # wrongly collapse legitimate isoacceptor pairs (Leu-UUR/taa vs
    # Leu-CUN/tag, same for Ser) into one. A feature whose anticodon
    # couldn't be recovered is never removed here — left visibly duplicate
    # is safer than discarding the wrong copy. ─────────────────────────────
    by_aa_anticodon: dict[tuple[str, str], list] = {}
    skipped_no_anticodon: list[dict] = []
    for feat in arwen_valid_trnas:
        product = feat.qualifiers.get('product', [''])[0]
        aa = _product_to_aa(product)
        if not aa:
            continue
        anticodon = feat.qualifiers.get('anticodon', [None])[0]
        if anticodon is None:
            skipped_no_anticodon.append({
                'product': product,
                'start':   int(feat.location.start),
                'end':     int(feat.location.end),
            })
            continue
        by_aa_anticodon.setdefault((aa, anticodon), []).append(feat)

    dedup_removed_info: list[dict] = []
    dedup_spans: set[tuple[int, int, str]] = set()
    for (aa, anticodon), feats in by_aa_anticodon.items():
        if len(feats) <= 1:
            continue
        ordered = sorted(
            feats,
            key=lambda f: (
                _feature_score(f) is None,
                -(_feature_score(f) or 0.0),
                int(f.location.start),
            ),
        )
        for feat in ordered[1:]:
            product = feat.qualifiers.get('product', [''])[0]
            dedup_spans.add((int(feat.location.start), int(feat.location.end), product))
            dedup_removed_info.append({
                'product':   product,
                'anticodon': anticodon,
                'start':     int(feat.location.start),
                'end':       int(feat.location.end),
            })

    if dedup_spans:
        def _is_dedup_span(f) -> bool:
            if f.type not in ('tRNA', 'gene'):
                return False
            product = f.qualifiers.get('gene', f.qualifiers.get('product', ['']))[0]
            return (int(f.location.start), int(f.location.end), product) in dedup_spans

        record.features = [f for f in record.features if not _is_dedup_span(f)]
        arwen_valid_trnas = [f for f in record.features if f.type == 'tRNA']

    # What ARWEN already covers, on the same (amino acid, anticodon) key as
    # step 1b. On the amino acid alone one annotated Leu or Ser would block the
    # other isoacceptor for good, which is the whole case this exists for: in
    # stingless bee 21 tRNAs were annotated including one Leu, and the 22nd is the
    # other Leu. A feature whose anticodon could not be recovered keeps blocking
    # by amino acid alone -- with no anticodon there is nothing to tell the two
    # isoacceptors apart, and adding a second one blind is worse than missing it.
    # The MiTFi whole-molecule pass runs first, so a feature with no
    # /anticodon -- MitoFinder writes none -- can take it from a MiTFi hit of the
    # same amino acid on the same strand and span. In the stingless bee
    # read-backbone every one of the 21 tRNAs matched a hit exactly, and without
    # this the annotated tRNA-Leu2 blocked the tRNA-Leu1 by amino acid alone.
    fasta_path = outdir / 'assembly_for_mitfi.fasta'
    SeqIO.write(record, str(fasta_path), 'fasta')
    hits = _run_mitfi(fasta_path, mitfi_jar, genetic_code,
                      outdir / 'mitfi_raw_output.txt')

    def _anticodon_from_hits(feat, aa):
        s0, e0 = int(feat.location.start), int(feat.location.end)
        for h in hits:
            hs0, he0 = h['start'] - 1, h['end']
            ov = min(e0, he0) - max(s0, hs0)
            if (_AA_TO_THREE.get(h['aa'], h['aa']) == aa
                    and (1 if h['strand'] == 'plus' else -1) == feat.location.strand
                    and ov >= 0.9 * max(e0 - s0, he0 - hs0)):
                return h['anticodon']
        return None

    arwen_cov: set[tuple[str, str]] = set()
    arwen_aa_only: set[str] = set()
    anticodon_from_mitfi: list[dict] = []
    for feat in arwen_valid_trnas:
        aa = _product_to_aa(feat.qualifiers.get('product', [''])[0])
        if not aa:
            continue
        anticodon = feat.qualifiers.get('anticodon', [None])[0]
        if anticodon is None:
            anticodon = _anticodon_from_hits(feat, aa)
            if anticodon is not None:
                anticodon_from_mitfi.append({
                    'product':   feat.qualifiers.get('product', [''])[0],
                    'position':  f"{int(feat.location.start) + 1}..{int(feat.location.end)}",
                    'anticodon': anticodon,
                })
        if anticodon is None:
            arwen_aa_only.add(aa)
        else:
            arwen_cov.add((aa, _norm_anticodon(anticodon)))

    # ── Step 2-3: run MiTFi, add only amino acids absent from arwen_valid ────
    # Coverage on the MiTFi side is keyed on (amino acid, anticodon), not on the
    # amino acid alone. Leu and Ser each have two isoacceptor tRNAs and
    # _AA_TO_THREE maps L1/L2 to 'Leu' and S1/S2 to 'Ser', so keying on the
    # amino acid let the first Leu hit swallow the second -- the tRNA-Leu1 of
    # stingless bee would be dropped even when MiTFi did report it. Step 1b
    # already groups ARWEN duplicates on the pair; this puts step 3 on the same
    # key. The whole-molecule MiTFi hits were computed above.
    mitfi_added_info: list[dict] = []
    mitfi_seen: set[tuple[str, str]] = set()

    def _add_hit(hit: dict, source: str) -> None:
        aa = _AA_TO_THREE.get(hit['aa'], hit['aa'])
        key = (aa, _norm_anticodon(hit['anticodon']))
        if aa in arwen_aa_only or key in arwen_cov or key in mitfi_seen:
            return
        record.features.append(_hit_to_feature(hit))
        mitfi_seen.add(key)
        mitfi_added_info.append({
            'product':   f"tRNA-{aa}",
            'anticodon': hit['anticodon'],
            'evalue':    hit['evalue'],
            'position':  f"{hit['start']}..{hit['end']}",
            'source':    source,
        })

    for hit in hits:
        _add_hit(hit, 'whole_molecule')

    # ── Step 3b: rescan the intergenic gaps one at a time ───────────────────
    # A tRNA the whole-molecule pass leaves out can still be found in an
    # isolated window, because MiTFi's reporting floor competes with every other
    # hit on the molecule. In the stingless bee read-backbone contig the tRNA-Leu1
    # scores 12.52 against the curated molecule's 13.10 and does not make the
    # whole-molecule output, while a 211 nt window around it has MiTFi call it
    # at the same 62 nt as the manual curation, in the canonical position
    # between rrnL and ND1. That is where the 22nd tRNA came from.
    gaps: list[tuple[int, int]] = []
    if sum(1 for f in record.features if f.type == 'tRNA') < expected_trna_count:
        gaps = _intergenic_gaps(record)
        seq = str(record.seq)
        for g0, g1 in gaps:
            w0 = max(0, g0 - _GAP_FLANK_NT)
            w1 = min(len(seq), g1 + _GAP_FLANK_NT)
            tag = f'gap_{g0 + 1}_{g1}'
            gap_fa = outdir / f'{tag}.fa'
            gap_fa.write_text(f'>{record.id}_{tag}\n{seq[w0:w1]}\n', encoding='utf-8')
            for hit in _run_mitfi(gap_fa, mitfi_jar, genetic_code,
                                  outdir / f'{tag}_mitfi.txt'):
                # Window coordinates are 1-based on the window; w0 is its 0-based
                # offset in the molecule.
                hit = dict(hit, start=hit['start'] + w0, end=hit['end'] + w0)
                mid = (hit['start'] - 1 + hit['end']) // 2
                if g0 <= mid < g1:
                    _add_hit(hit, tag)

    record.features.sort(key=lambda f: int(f.location.start))

    trnas_after = sum(1 for f in record.features if f.type == 'tRNA')
    audit['trnas_after']         = trnas_after
    audit['arwen_kept']          = len(arwen_valid_trnas)
    audit['arwen_removed']       = arwen_removed_info
    audit['arwen_deduplicated']  = {
        'n':            len(dedup_removed_info),
        'amino_acids':  sorted({aa for (aa, ac), feats in by_aa_anticodon.items() if len(feats) > 1}),
        'removed':      dedup_removed_info,
    }
    audit['dedup_skipped_no_anticodon'] = skipped_no_anticodon
    audit['anticodon_from_mitfi'] = anticodon_from_mitfi
    audit['mitfi_added']         = mitfi_added_info
    audit['gap_rescan']          = {'n_gaps': len(gaps), 'min_gap_nt': _GAP_RESCAN_MIN_NT}

    return audit
