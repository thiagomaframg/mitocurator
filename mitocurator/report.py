"""Self-contained HTML report of a run — the page a suggest run is reviewed in.

One file, no external assets, opened straight from the output directory. It
shows the molecule map, each local-consensus candidate with its evidence and the
checks the gates do not make, the protein alignment of the annotation and of the
candidate against the reference, where each reference protein came from, and the
CDS QC. In a suggest run each SUGGEST candidate gets a checkbox, and the page
writes the apply config — the run's own config with `local_consensus.mode:
apply`, a new outdir, and `apply_genes` and `approved_candidates` set to what was
ticked.

Two checks here exist because of bugs found by reading candidates by hand:
the splice offset (the apply writes the candidate over the span the anchor
gives, which need not be where the candidate lands in the assembly) and the
neighbour check (a splice that rewrites bases of the next gene, as an N tail
reaching into ND6 did). Neither changes a verdict; both are shown.
"""
from __future__ import annotations

import csv
import html
import json
import re
import warnings
from pathlib import Path

import yaml
from Bio import Align, SeqIO
from Bio.Align import substitution_matrices
from Bio.Seq import Seq

from .io import feature_name
from .refinement import _normalize_token
from .two_base_sites import site_id
from .utils import cds_table, coding_nt, safe_get

E = html.escape
_CAND = ("APPLIED", "SUGGEST")
_PLACEHOLDER = "__APPLY_GENES__"
_IDS_PLACEHOLDER = "__APPROVED_CANDIDATES__"
_SITES_PLACEHOLDER = "__APPROVED_TWO_BASE_SITES__"
_LINE = 60


def report_filename(config: dict) -> str:
    """report_<project.organism>.html, or report.html when no organism is set."""
    organism = str(safe_get(config, ["project", "organism"], "") or "")
    slug = re.sub(r"[^\w.-]+", "_", organism).strip("_.")
    return f"report_{slug}.html" if slug else "report.html"


def _gene(f) -> str:
    return _normalize_token(feature_name(f))


def _loc(f) -> str:
    # Part by part: a join across the origin reports start/end as the whole molecule.
    parts = f.location.parts[::-1] if f.location.strand == -1 else f.location.parts   # GenBank order
    spans = [f"{int(p.start) + 1}..{int(p.end)}" for p in parts]
    s = spans[0] if len(spans) == 1 else f"join({','.join(spans)})"
    return f"complement({s})" if f.location.strand == -1 else s


def _protein(nt: str, code: int) -> str:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        aa = str(Seq(nt.upper()).translate(table=code))
    return aa[:-1] if aa.endswith("*") else aa


# ── inputs ──────────────────────────────────────────────────────────────────

def _slot(entry: dict) -> tuple[str, bool]:
    return entry["gene"], entry.get("problem") == "TRUNCATED_STOP_UNANNOTATED"


def _last_run_entries(lc_dir: Path) -> list[dict]:
    """The current run's entries, for a report built after the run.

    audit_log.jsonl is append-only across runs; summary.tsv is rewritten by every
    run and carries its run_id, so the run is the log's entries with that id. Logs
    from before run_id: the genes in summary.tsv, each with its last entry (a
    truncated-stop entry comes on top of the gene's own, so it is counted apart).
    """
    log, summ = lc_dir / "audit_log.jsonl", lc_dir / "summary.tsv"
    if not log.exists() or not summ.exists():
        return []
    entries = [json.loads(line) for line in log.read_text().splitlines() if line.strip()]
    rows = list(csv.DictReader(open(summ), delimiter="\t"))
    if not rows:
        # No gene in the run: only what was logged about the whole molecule.
        last = [a for a in entries if a.get("run_id") == entries[-1].get("run_id")] \
            if entries else []
        return last if all(a["gene"] == "(molecule)" for a in last) else []
    run_id = rows[0].get("run_id")
    if run_id:
        return [a for a in entries if a.get("run_id") == run_id]
    last = {_slot(a): a for a in entries}
    return [last[_slot(r)] for r in rows if _slot(r) in last]


def reference_provenance(ref_gb: Path, code: int) -> dict[str, dict]:
    """Where each reference protein comes from, with the loader's precedence.

    local_consensus._load_ref_proteins takes every record in the file and the
    last record carrying a gene wins. That is silent there; here every record
    that carried the gene is kept, so the report can say which one was overridden.
    """
    prov: dict[str, dict] = {}
    for rec in SeqIO.parse(str(ref_gb), "genbank"):
        org = rec.annotations.get("organism", "")
        for f in rec.features:
            if f.type != "CDS":
                continue
            raw = f.qualifiers.get("gene", f.qualifiers.get("product", [None]))[0]
            if raw is None:
                continue
            g = _normalize_token(raw)
            loc = str(f.location)
            entry = {
                "accession": rec.id, "organism": org,
                "partial": "<" in loc or ">" in loc,
                "aa": _protein(coding_nt(f, rec.seq), cds_table(f, code)),
                "overridden": [],
            }
            if g in prov:
                entry["overridden"] = prov[g]["overridden"] + [prov[g]["accession"]]
            prov[g] = entry
    return prov


def _apply_config_text(config_path: Path, outdir: Path) -> str:
    """The run's own config, set to apply, with placeholders for apply_genes,
    approved_candidates and approved_two_base_sites."""
    raw = yaml.safe_load(Path(config_path).read_text()) or {}
    base = str(outdir).rstrip("/")
    for suffix in ("_suggest_output", "_suggest", "_output"):
        if base.endswith(suffix):
            base = base[: -len(suffix)]
            break
    raw.setdefault("output", {})["outdir"] = base + "_apply_output"
    lc = raw.setdefault("local_consensus", {})
    lc["mode"] = "apply"
    lc["apply_genes"] = _PLACEHOLDER
    lc["approved_candidates"] = _IDS_PLACEHOLDER
    lc["approved_two_base_sites"] = _SITES_PLACEHOLDER
    lc.pop("apply_without_review", None)
    return yaml.safe_dump(raw, sort_keys=False, allow_unicode=True)


# ── checks the gates do not make ────────────────────────────────────────────

def _span(ev):
    _, span, strand = ev["splice_coords"].rsplit(":", 2)
    st, en = (int(x) for x in span.split("-"))
    return st, en, strand


def _splice_offsets(asm: str, ev: dict, cand: str):
    """(d5, d3, identity) between where the candidate lands and the excised span.

    d > 0: assembly bases outside the gene the splice would delete; d < 0: bases
    it would duplicate. Global alignment with free assembly ends.
    """
    al = Align.PairwiseAligner(mode="global", match_score=2, mismatch_score=-3,
                               open_gap_score=-6, extend_gap_score=-1)
    al.end_deletion_score = 0     # assembly ends are free
    al.wildcard = "N"
    st, en, strand = _span(ev)
    c = cand.upper() if strand == "+" else str(Seq(cand).reverse_complement()).upper()
    lo = max(0, st - 150)
    aln = al.align(asm[lo:en + 150], c)[0]
    b = aln.aligned[0]
    fs, fe = lo + int(b[0][0]), lo + int(b[-1][1])
    ident = 100 * sum(x == y for x, y in zip(str(aln[0]), str(aln[1])) if x != "-") / len(c)
    d5, d3 = fs - st, en - fe
    return (d5, d3, ident) if strand == "+" else (d3, d5, ident)


def _neighbour_changes(record, asm: str, ev: dict, cand: str, gene: str) -> list[str]:
    """Features other than the gene whose bases the splice would change."""
    st, en, strand = _span(ev)
    new = cand.upper() if strand == "+" else str(Seq(cand).reverse_complement()).upper()

    def mapped(p):
        q = (p - st) if (p - st) < (en - p) else len(new) - (en - p)
        return new[q] if 0 <= q < len(new) else None

    out = []
    for f in record.features:
        if f.type not in ("CDS", "tRNA", "rRNA") or (f.type == "CDS" and _gene(f) == gene):
            continue
        fs, fe = int(f.location.start), int(f.location.end)
        a, b = max(fs, st), min(fe, en)
        if a >= b:
            continue
        name = feature_name(f)
        if fs >= st and fe <= en:
            out.append(f"{name} ({f.type}) lies inside the span and would be rewritten, "
                       f"but stays annotated")
            continue
        changed = [p for p in range(a, b) if mapped(p) is not None and mapped(p) != asm[p]]
        if changed:
            nn = sum(1 for p in changed if mapped(p) == "N")
            out.append(f"changes {len(changed)} nt of {name} ({f.type})"
                       + (f", {nn} of them to N" if nn else ""))
    return out


# ── protein alignment ───────────────────────────────────────────────────────

def _aligner():
    al = Align.PairwiseAligner(mode="global")
    al.substitution_matrix = substitution_matrices.load("BLOSUM62")
    al.open_gap_score = -10
    al.extend_gap_score = -0.5
    return al


def _alignment_html(ref: str, qry: str, label: str) -> str:
    if not ref or not qry:
        return ""
    al = _aligner()
    # Ambiguous codons translate to letters BLOSUM62 lacks (J = I/L): align them as X.
    ok = set(al.substitution_matrix.alphabet)
    ref_a, qry_a = ("".join(c if c in ok else "X" for c in s) for s in (ref, qry))
    aln = al.align(ref_a, qry_a)[0]
    r, q = str(aln[0]), str(aln[1])
    same = sum(1 for x, y in zip(r, q) if x == y and x != "-")
    diffs = sum(1 for x, y in zip(r, q) if x != y)
    lines = []
    rpos = qpos = 0
    for i in range(0, len(r), _LINE):
        rr, qq = r[i:i + _LINE], q[i:i + _LINE]
        mid = "".join("|" if x == y and x != "-" else " " for x, y in zip(rr, qq))
        qh = "".join(f'<span class="d">{E(y)}</span>' if x != y else E(y) for x, y in zip(rr, qq))
        lines.append(f"ref   {rpos + 1:>5} {E(rr)}\n            {mid}\n"
                     f"{label[:5]:<5} {qpos + 1:>5} {qh}")
        rpos += sum(1 for x in rr if x != "-")
        qpos += sum(1 for y in qq if y != "-")
    head = (f"<p class='sub'>{E(label)} vs reference: {same}/{len(ref)} reference residues "
            f"identical, {diffs} alignment columns differ (substitutions and gaps)</p>")
    return head + "<pre class='aln'>" + "\n\n".join(lines) + "</pre>"


# ── positions with two bases ────────────────────────────────────────────────

_SUSPECT = {
    "one_strand": "second base on one strand only",
    "divergent_reads": "the reads of one base differ much more from the molecule",
    "clipped_reads": "the reads of one base are mostly cut short",
    "repeat": "in or next to a repeated stretch, where copies mix",
}


def _two_base_html(entry: dict | None, entries: list[dict], suggest: bool) -> str:
    """The section on positions where the reads split between two bases."""
    head = "<h2 id='two-base'>Positions with two bases</h2>"
    if entry is None:
        return head + "<p>Not examined in this run.</p>"
    ev = entry["evidence"]
    # What each candidate does at a site: {position: (gene, action, site)}
    done = {s["position"]: (a["gene"], a["action"], s) for a in entries
            for s in (a.get("evidence") or {}).get("molecule_two_base_sites") or []}

    def row(s: dict) -> str:
        where = "<br>".join(
            f"<b>{E(f['gene'])}</b>" + (
                f" codon {f['codon']}: " + (
                    f"{E(f['major_aa'])}, no change" if f["major_aa"] == f["minor_aa"]
                    else f"<b>{E(f['major_aa'])} / {E(f['minor_aa'])}</b>")
                if "codon" in f else "") for f in s["features"]) or "between genes"
        gene, act, c = done.get(s["position"], (None, None, None))
        what, chosen, box = "", False, ""
        if c:
            base = c["candidate_base"]
            chosen = act in _CAND and base in (s["major_base"], s["minor_base"]) \
                and c["written_base"] == base != s["input_base"]
            kept = c["written_base"] != base
            if act not in _CAND:
                what = f"candidate of {gene} has {base}, not written ({act})"
            elif kept and suggest:
                what = f"the candidate of {gene} has {base}; apply keeps {s['input_base']}"
                if base != "N":
                    what += " unless ticked"
                    box = (f'<label><input type="checkbox" class="site" value="{E(site_id(c))}" '
                           f'data-gene="{E(gene)}"> write {E(base)}</label>')
            elif kept:
                what = f"{s['input_base']} kept; the candidate of {gene} had {base}"
            elif chosen:
                what = f"the candidate of {gene} {'writes' if suggest else 'wrote'} {base}"
            else:
                what = f"unchanged by the candidate of {gene}"
        why = "; ".join(_SUSPECT[r] for r in s["suspect"])
        cls = " class='warnrow'" if chosen or box else ""
        return (
            f"<tr{cls}><td class='num'><b>{s['position']}</b></td><td>{where}</td>"
            f"<td><code>{E(s['input_base'])}</code></td>"
            f"<td class='num'>{s['major_base']} {s['major_reads']} "
            f"({s['major_strands'][0]}+ {s['major_strands'][1]}−)</td>"
            f"<td class='num'>{s['minor_base']} {s['minor_reads']} "
            f"({s['minor_strands'][0]}+ {s['minor_strands'][1]}−)</td>"
            f"<td class='num'>{100 * s['minor_fraction']:.0f}%</td>"
            f"<td class='num'>{s['major_divergence_pct']:.1f} / {s['minor_divergence_pct']:.1f}</td>"
            f"<td>{E(what)}{'<br>' + box if box else ''}</td>"
            + (f"<td class='flags'>{E(why)}</td>" if why else "") + "</tr>")

    def table(sites: list[dict], why: bool) -> str:
        return ("<div class='card'><table><thead><tr><th>position</th><th>gene, residue</th>"
                "<th>input</th><th>major base</th><th>second base</th><th>second (%)</th>"
                "<th>read differences (%)<br>major / second</th><th>candidate</th>"
                + ("<th>why suspect</th>" if why else "") + "</tr></thead><tbody>"
                + "".join(row(s) for s in sites) + "</tbody></table></div>")

    good = [s for s in ev["sites"] if not s["suspect"]]
    bad = [s for s in ev["sites"] if s["suspect"]]
    out = [head, "<p class='sub'>Where a second base is in at least 20% of the reads, over the "
           f"whole molecule ({ev['positions_scanned']:,} positions with enough reads). The reads "
           "show the mixture, not its cause: it can be heteroplasmy, a nuclear copy (NUMT), more "
           "than one individual or contamination. Positions and bases are those of "
           "<code>refined.gb</code>, plus strand; a read pair counts once, the strands (+ −) "
           "count each read.</p>",
           table(good, False) if good else "<p>No reliable position with two bases.</p>"]
    if bad:
        out.append(f"<details><summary>{len(bad)} suspect position(s): the reads of one of the "
                   f"bases look misplaced or wrong</summary>{table(bad, True)}</details>")
    return "".join(out)


# ── the page ────────────────────────────────────────────────────────────────

def write_report(config: dict, config_path: Path, root: Path,
                 lc_entries: list[dict] | None = None) -> Path:
    code = int(safe_get(config, ["project", "genetic_code"], 5))
    lc_mode = safe_get(config, ["local_consensus", "mode"], "suggest")
    lc_dir = root / safe_get(config, ["output", "step_dirs", "local_consensus"], "05_local_consensus")
    fm_dir = root / safe_get(config, ["output", "step_dirs", "final_molecule"], "07_final_molecule")

    entries = lc_entries if lc_entries is not None else _last_run_entries(lc_dir)
    molecule = [a for a in entries if a.get("gene") == "(molecule)"]
    entries = [a for a in entries if a.get("gene") != "(molecule)"]
    two_base = next((a for a in molecule if a["problem"] == "TWO_BASE_SITES"), None)
    molecule = [a for a in molecule if a is not two_base]

    refined = SeqIO.read(root / "04_refinement" / "refined.gb", "genbank")
    final_gb = fm_dir / "final_molecule.gb"
    # With the final step off, a final_molecule.gb there is from an earlier run.
    if not safe_get(config, ["final_molecule", "enabled"], True):
        final_gb = (lc_dir / "repaired.gb" if lc_mode == "apply"
                    else root / "04_refinement" / "refined.gb")
    final = SeqIO.read(final_gb, "genbank") if final_gb.exists() else refined
    suggest = lc_mode != "apply"
    base = final   # what the user opens; in suggest only rotated, nothing applied
    asm = str(refined.seq).upper()
    ann_cds = {_gene(f): f for f in refined.features if f.type == "CDS"}

    ref_gb = safe_get(config, ["input", "reference_gb"], None)
    prov = reference_provenance(Path(ref_gb), code) if ref_gb and Path(ref_gb).exists() else {}

    cand_genes = {_normalize_token(a["gene"]) for a in entries if a["action"] in _CAND}
    word = "candidate" if suggest else "applied"

    # map
    L, W, rh = len(base.seq), 1100, 26
    colors = {"CDS": "var(--cds)", "rRNA": "var(--rrna)", "tRNA": "var(--trna)"}
    svg = [f'<svg viewBox="0 0 {W} 150" class="map" role="img" aria-label="linear map">',
           f'<line x1="0" x2="{W}" y1="75" y2="75" class="axis"/>']
    for k in range(0, L, 2000):
        x = k / L * W
        svg.append(f'<line x1="{x:.1f}" x2="{x:.1f}" y1="72" y2="78" class="axis"/>'
                   f'<text x="{x + 2:.1f}" y="92" class="tick">{k // 1000} kb</text>')
    for f in base.features:
        if f.type in ("misc_feature", "D-loop", "rep_origin", "misc_region") and len(f) > 50:
            for p in f.location.parts:
                x0, x1 = int(p.start) / L * W, int(p.end) / L * W
                svg.append(f'<rect x="{x0:.1f}" y="70" width="{max(x1 - x0, 1):.1f}" height="10" '
                           f'class="cr"><title>{E(feature_name(f))} {_loc(f)}</title></rect>')
    for f in base.features:
        if f.type not in colors:
            continue
        plus = f.location.strand != -1
        y = 75 - rh - 2 if plus else 77
        hl = f.type == "CDS" and _gene(f) in cand_genes
        for p in f.location.parts:
            svg.append(f'<rect x="{int(p.start) / L * W:.1f}" y="{y}" '
                       f'width="{max(len(p) / L * W, 1.5):.1f}" height="{rh}" '
                       f'fill="{colors[f.type]}" class="{"hl" if hl else ""}">'
                       f'<title>{E(feature_name(f))} {f.type} {_loc(f)}</title></rect>')
        big = max(f.location.parts, key=len)
        x0, x1 = int(big.start) / L * W, int(big.end) / L * W
        if f.type != "tRNA" and x1 - x0 > 28:
            svg.append(f'<text x="{(x0 + x1) / 2:.1f}" y="{y + 17}" class="lab" '
                       f'text-anchor="middle">{E(feature_name(f))}</text>')
        if hl:
            svg.append(f'<text x="{(x0 + x1) / 2:.1f}" y="{14 if plus else 140}" class="hltxt" '
                       f'text-anchor="middle">{"▼" if plus else "▲"} {word}</text>')
    svg.append("</svg>")

    # candidates
    rows, cards, warn_neigh, warn_splice, warn_length = [], [], set(), set(), set()
    for a in entries:
        ev, c = a.get("evidence") or {}, a.get("candidate") or {}
        g, act = _normalize_token(a["gene"]), a["action"]
        seq = (c.get("sequence_nt") or "").upper()
        af = ann_cds.get(g)
        ann_nt = str(af.extract(refined.seq)).upper() if af is not None else ""
        flags = []
        n = seq.count("N")
        if seq and seq == ann_nt:
            flags.append("identical to the annotated CDS, base for base (applying it changes nothing)")
        if act in _CAND and n:
            tail = len(seq) - len(seq.rstrip("N"))
            flags.append(f"{n} N would be written into the molecule"
                         + (f", {tail} of them in the 3′ tail" if tail else ""))
        for s in ev.get("molecule_two_base_sites") or []:
            base = s["candidate_base"]
            if act in _CAND and base in (s["major_base"], s["minor_base"]) \
                    and base != s["input_base"]:
                flags.append(
                    f"chooses {base} at {s['position']}, where the reads have two bases "
                    f"({s['major_base']} {s['major_reads']}, {s['minor_base']} {s['minor_reads']}"
                    f"{'; suspect' if s['suspect'] else ''})"
                    + (f"; apply keeps {s['input_base']} unless ticked under Positions with two bases"
                       if s["written_base"] != base else ""))
        if ev.get("neighbour_regression"):
            flags.append("the splice breaks " + "; ".join(
                f"{k}: {v}" for k, v in ev["neighbour_regression"].items()))
            warn_neigh.add(g)
        if ev.get("length_budget_exceeded"):
            warn_length.add(g)
            flags.append(f"inserts more than the splice removes (ratio {ev.get('length_budget_ratio')})")
        if ev.get("drops_terminal_stop"):
            flags.append("drops the stop codon the annotation had")
        if ev.get("invalid_ends"):
            flags.append(f"no valid {' and '.join(ev['invalid_ends'])} end (start codon, stop or T/TA)")
        if ev.get("candidate_incomplete_stop"):
            flags.append(f"ends in a truncated stop ({ev['candidate_incomplete_stop']}) right before the "
                         f"next RNA, completed by polyadenylation; written with /transl_except")
        if a.get("problem") == "TRUNCATED_STOP_UNANNOTATED":
            flags.append(f"annotation only: the {ev.get('added_nt')} before {ev.get('neighbour')} is a "
                         f"truncated stop, completed by polyadenylation; no base changes")
        if ev.get("worse_by_reference"):
            flags.append("worse than the annotation against the reference")
        if act in _CAND and seq and ev.get("splice_coords"):
            d5, d3, idt = _splice_offsets(asm, ev, seq)
            if idt < 97:
                flags.append(f"splice not measurable: {idt:.1f}% identity between candidate and assembly")
            elif d5 or d3:
                flags.append(f"splice misplaced: {d5:+d} nt at the 5′ end, {d3:+d} at the 3′ end "
                             f"(positive = assembly bases outside the gene deleted; negative = duplicated)")
                warn_splice.add(g)
            for h in _neighbour_changes(refined, asm, ev, seq, g):
                flags.append("the splice " + h)
                if not h.endswith("stays annotated"):
                    warn_neigh.add(g)
        p = prov.get(g)
        if p and p["partial"]:
            flags.append(f"reference protein from {p['accession']} is partial (< or >): "
                         f"a gene measured against it can come out short")

        def pair(x, y):
            fx = "—" if x is None else f"{x:.1f}"
            fy = "—" if y is None else f"{y:.1f}"
            return f"{fx} → {fy}"
        cls = "ok" if act in _CAND else ("rej" if act.startswith("REJECTED") else "neu")
        pick = (f'<input type="checkbox" class="pick" value="{E(c["candidate_id"])}" '
                f'data-gene="{E(a["gene"])}" aria-label="apply {E(a["gene"])}">'
                if suggest and act == "SUGGEST" and c.get("candidate_id") else "")
        span = "—"
        if ev.get("splice_coords"):
            st, en, strand = _span(ev)
            span = f"{st + 1}..{en} ({strand})"
        rows.append(
            f"<tr><td>{pick}</td><td><a href='#g-{E(g)}'><b>{E(a['gene'])}</b></a></td>"
            f"<td><code>{E(a.get('problem') or '')}</code></td>"
            f"<td><span class='pill {cls}'>{E(act)}</span></td>"
            f"<td class='num'>{len(ann_nt) or '—'} → {c.get('length_nt', '—')}</td>"
            f"<td class='num'>{ev.get('stop_codons_before', '—')} → {c.get('internal_stops', '—')}</td>"
            f"<td class='num'>{n if seq else '—'}</td>"
            f"<td class='num'>{pair(ev.get('annotated_protein_identity_pct'), ev.get('ref_protein_identity_pct'))}</td>"
            f"<td class='num'>{pair(ev.get('annotated_protein_coverage_pct'), ev.get('ref_protein_coverage_pct'))}</td>"
            f"<td class='num'>{ev.get('reads_used_in_mafft', '—')}"
            f"{' pseudoreads' if ev.get('candidate_source') == 'racon_consensus' else ''}</td>"
            f"<td class='num'>{E(span)}</td>"
            f"<td class='flags'>{'<br>'.join(E(x) for x in flags)}</td></tr>")

        ref_aa = p["aa"] if p else ""
        aln = ""
        if ref_aa:
            aln = (_alignment_html(ref_aa, _protein(ann_nt, code), "annotation")
                   + (_alignment_html(ref_aa, _protein(seq, code), "candidate") if seq else ""))
        src = (f"reference: {E(p['accession'])} <i>{E(p['organism'])}</i>, {len(ref_aa)} aa"
               if p else "no reference protein for this gene")
        # The racon route counts copies of one consensus sequence, not reads.
        racon = ev.get("candidate_source") == "racon_consensus"
        count = ("<b>racon consensus route:</b> the numbers below count copies of the "
                 "consensus (pseudoreads), not reads. Pseudoreads" if racon else "reads")
        in_mafft = ev.get("reads_used_in_mafft", "—")
        filled = "".join(f", {f['run_nt']} Ns bridged by {f['filled_nt']} nt from read pairs"
                         for f in ev.get("n_runs_filled", []))
        chosen = (f"chosen by mapping, in MAFFT {in_mafft}{filled}"
                  if ev.get("read_selection") == "mapping" else
                  f"with a tblastn hit "
                  f"{ev.get('reads_with_tblastn_hit', '—')}, passing the stop filter "
                  f"{ev.get('reads_passing_stop_filter', '—')}, in MAFFT {in_mafft}; "
                  f"read identity cutoff {ev.get('reads_pident_cutoff', '—')}% "
                  f"({E(str(ev.get('pident_cutoff_method', '—')))}), "
                  f"{ev.get('reads_discarded_low_pident', '—')} reads below it")
        cards.append(
            f"<details id='g-{E(g)}' class='card'><summary><b>{E(a['gene'])}</b> · "
            f"<span class='pill {cls}'>{E(act)}</span> · {src}</summary>"
            f"<p class='sub'>{count} fetched {ev.get('reads_fetched_from_bam', '—')}, {chosen}</p>"
            f"{aln or '<p class=sub>no alignment: reference or candidate missing</p>'}</details>")

    # reference provenance
    prov_rows = "".join(
        f"<tr class='{'warnrow' if v['partial'] or v['overridden'] else ''}'><td><b>{E(g)}</b></td>"
        f"<td><code>{E(v['accession'])}</code></td><td><i>{E(v['organism'])}</i></td>"
        f"<td class='num'>{len(v['aa'])}</td>"
        f"<td>{'partial' if v['partial'] else 'complete'}</td>"
        f"<td>{E(', '.join(v['overridden'])) if v['overridden'] else ''}</td></tr>"
        for g, v in prov.items())

    # CDS QC
    qrows, bad = [], 0
    qc_tsv = root / "06_gene_qc" / "gene_qc.tsv"
    for r in (csv.DictReader(open(qc_tsv), delimiter="\t") if qc_tsv.exists() else []):
        if r["feature_type"] != "CDS":
            continue
        stops = r["internal_stop_count"]
        bad += stops not in ("0", ".", "")
        cls = "rej" if stops not in ("0", ".", "") else ("ok" if r["status"] == "OK" else "neu")
        mark = " ●" if _normalize_token(r["gene_normalized"]) in cand_genes else ""
        qrows.append(
            f"<tr><td><b>{E(r['gene'])}</b>{mark}</td><td class='num'>{r['start']}..{r['end']} "
            f"({r['strand']})</td><td class='num'>{r['length_nt']}</td><td class='num'>{r['length_aa']}</td>"
            f"<td class='num'>{stops}</td><td>{E(r['terminal_stop'])}</td>"
            f"<td><span class='pill {cls}'>{E(r['status'])}</span></td>"
            f"<td class='flags'>{E(r['comment'] if r['comment'] != '.' else '')}</td></tr>")

    counts: dict[str, int] = {}
    for a in entries:
        counts[a["action"]] = counts.get(a["action"], 0) + 1
    n_type = {t: sum(1 for f in final.features if f.type == t) for t in ("CDS", "rRNA", "tRNA")}
    cr = [f for f in final.features if f.type in ("D-loop", "misc_feature")
          and "control" in json.dumps(f.qualifiers).lower()]
    cr_txt = ", ".join(f"{_loc(f)} ({len(f):,} bp)" for f in cr) or "not annotated"

    export = ""
    if suggest and any(a["action"] == "SUGGEST" for a in entries):
        tpl = json.dumps(_apply_config_text(config_path, root)).replace("</", "<\\/")
        name = Path(config_path).stem + "_apply.yaml"
        export = f"""<h2>Apply config</h2>
<p>Tick the SUGGEST candidates to apply in the candidate table. Unticked candidates are
still rebuilt by the apply run and logged as <code>NOT_SELECTED</code> or
<code>NOT_APPROVED</code>, and so is any candidate that no longer matches the one shown
here. The config is this run's own, with <code>local_consensus.mode: apply</code> and a new
<code>output.outdir</code>. Copy it, save it as <code>{E(name)}</code> and pass that file to
<code>mitocurator run --config</code>.</p>
<p><button id="copy" type="button">Copy apply config</button> <span id="msg" class="sub"></span></p>
<pre id="cfg" class="cfg"></pre>
<script>
const TPL = {tpl};
const PH = {json.dumps(_PLACEHOLDER)}, PH_IDS = {json.dumps(_IDS_PLACEHOLDER)};
const PH_SITES = {json.dumps(_SITES_PLACEHOLDER)};
function render() {{
  const p = [...document.querySelectorAll('.pick:checked')];
  const g = [...new Set(p.map(x => x.dataset.gene))];
  const btn = document.getElementById('copy'), msg = document.getElementById('msg');
  btn.disabled = p.length === 0;
  msg.textContent = p.length ? p.length + ' candidate(s): ' + g.join(', ')
    : 'Tick at least one candidate.';
  document.getElementById('cfg').textContent = TPL.replace(PH, '[' + g.join(', ') + ']')
    .replace(PH_IDS, '[' + p.map(x => x.value).join(', ') + ']')
    .replace(PH_SITES, '[' + [...document.querySelectorAll('.site:checked')]
      .filter(x => g.includes(x.dataset.gene)).map(x => x.value).join(', ') + ']');
}}
document.querySelectorAll('.pick, .site').forEach(x => x.addEventListener('change', render));
document.getElementById('copy').addEventListener('click', async () => {{
  const cfg = document.getElementById('cfg'), msg = document.getElementById('msg');
  let ok = true;
  try {{ await navigator.clipboard.writeText(cfg.textContent); }}
  catch (e) {{  // no clipboard access (plain http, embedded viewer): copy the selection
    getSelection().selectAllChildren(cfg);
    ok = document.execCommand('copy');
  }}
  msg.textContent = ok ? 'Copied.' : 'The browser blocked the copy. The config is selected: press Ctrl+C or ⌘C.';
}});
render();
</script>"""

    title = f"MitoCurator — {safe_get(config, ['project', 'name'], root.name)}"
    organism = safe_get(config, ["project", "organism"], "") or ""
    banner = ""
    if warn_splice or warn_neigh or warn_length:
        banner = ("<div class='banner'><b>Read before applying:</b> "
                  + (f"misplaced splice in {', '.join(sorted(warn_splice))}. " if warn_splice else "")
                  + (f"the splice changes a neighbouring gene in {', '.join(sorted(warn_neigh))}. "
                     if warn_neigh else "")
                  + (f"possible duplication (inserts more than it removes) in "
                     f"{', '.join(sorted(warn_length))}. " if warn_length else "")
                  + "Details in the candidate table.</div>")
    # Diagnoses of the whole molecule (no gene of their own, so no row in the table).
    for a in molecule:
        ev = a.get("evidence") or {}
        genes = ev.get("genes_with_internal_stops") or {}
        banner += (f"<div class='banner'><b>{E(a.get('problem') or '')}</b>"
                   + (f" ({E(', '.join(sorted(genes)))})" if genes else "")
                   + f": {E(str(ev.get('reading') or ''))}</div>")
    no_ref = "" if prov else ("<div class='banner'>No <code>input.reference_gb</code>: every "
                              "reference-based step was skipped.</div>")

    page = f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>{E(title)}</title>
<style>
:root{{--bg:#fbfaf7;--fg:#1d1d1b;--mut:#6b6a66;--line:#dedbd3;--card:#fff;
--cds:#3b6ea8;--rrna:#c4823a;--trna:#6a9a5b;--cr:#b9b4a8;--hl:#c0392b;
--ok:#2e7d4f;--okbg:#e3f1e8;--rej:#a33a2c;--rejbg:#f6e2de;--neu:#6b6a66;--neubg:#ecebe6}}
@media (prefers-color-scheme:dark){{:root:not([data-theme="light"]){{--bg:#181816;--fg:#ecebe6;
--mut:#a09e98;--line:#34332f;--card:#222220;--cds:#6d9bd1;--rrna:#dba468;--trna:#8fbf7f;--cr:#5c5952;
--hl:#ff7b6b;--ok:#7fd1a0;--okbg:#1f3a2a;--rej:#ff9c8c;--rejbg:#43231e;--neu:#b5b3ad;--neubg:#2d2c29}}}}
body{{background:var(--bg);color:var(--fg);font:15px/1.5 system-ui,-apple-system,"Segoe UI",sans-serif;margin:0}}
main{{max-width:1180px;margin:0 auto;padding:28px 16px 60px}}
h1{{font-size:24px;margin:0 0 4px}} h2{{font-size:17px;margin:34px 0 10px;border-bottom:1px solid var(--line);padding-bottom:4px}}
.sub{{color:var(--mut);margin:4px 0 10px;font-size:13px}}
.kpis{{display:grid;grid-template-columns:repeat(auto-fit,minmax(150px,1fr));gap:10px}}
.kpi{{background:var(--card);border:1px solid var(--line);border-radius:8px;padding:10px 12px}}
.kpi b{{display:block;font-size:20px}} .kpi span{{color:var(--mut);font-size:13px}}
.card{{background:var(--card);border:1px solid var(--line);border-radius:8px;padding:12px;overflow-x:auto;margin:8px 0}}
summary{{cursor:pointer}}
.map{{width:100%;min-width:700px;height:auto}} .axis{{stroke:var(--mut);stroke-width:1}}
.tick{{fill:var(--mut);font-size:10px}} .lab{{fill:#fff;font-size:10px;font-weight:600;pointer-events:none}}
.cr{{fill:var(--cr)}} .hl{{stroke:var(--hl);stroke-width:3}} .hltxt{{fill:var(--hl);font-size:10px;font-weight:700}}
.legend span{{display:inline-flex;align-items:center;gap:5px;margin-right:16px;font-size:13px;color:var(--mut)}}
.legend i{{width:12px;height:12px;border-radius:2px;display:inline-block}}
table{{border-collapse:collapse;width:100%;font-size:13px}}
th,td{{text-align:left;padding:6px 8px;border-bottom:1px solid var(--line);vertical-align:top}}
th{{color:var(--mut);font-weight:600;white-space:nowrap}} .num{{font-variant-numeric:tabular-nums;white-space:nowrap}}
.pill{{padding:1px 7px;border-radius:10px;font-size:12px;white-space:nowrap}}
.pill.ok{{background:var(--okbg);color:var(--ok)}} .pill.rej{{background:var(--rejbg);color:var(--rej)}}
.pill.neu{{background:var(--neubg);color:var(--neu)}}
.flags{{color:var(--rej);font-size:12px;min-width:180px}} .warnrow td:first-child{{border-left:3px solid var(--hl)}}
.banner{{margin-top:14px;padding:10px 12px;border-radius:8px;background:var(--rejbg);color:var(--rej)}}
pre.aln,pre.cfg{{font:12px/1.35 ui-monospace,Menlo,Consolas,monospace;overflow-x:auto;background:var(--bg);
padding:8px;border-radius:6px;border:1px solid var(--line)}} .d{{background:var(--rejbg);color:var(--rej)}}
code{{font-size:12.5px}} .paths code{{word-break:break-all}}
button{{font:inherit;padding:6px 12px;border-radius:6px;border:1px solid var(--line);background:var(--card);color:var(--fg);cursor:pointer}}
button:disabled{{opacity:.5;cursor:not-allowed}}
</style></head><body><main>
<h1>{E(title)}</h1>
<p class="sub">MitoCurator · <b>{'suggest' if suggest else 'apply'}</b> run · <i>{E(organism)}</i> ·
genetic code {code} · reference <code>{E(str(ref_gb or '—'))}</code></p>
<div class="kpis">
<div class="kpi"><b>{len(refined.seq):,} → {len(final.seq):,} bp</b><span>input → final molecule</span></div>
<div class="kpi"><b>{n_type['CDS']} / {n_type['rRNA']} / {n_type['tRNA']}</b><span>CDS / rRNA / tRNA</span></div>
<div class="kpi"><b>{bad}</b><span>CDS with an internal stop{' (unrepaired)' if suggest else ''}</span></div>
<div class="kpi"><b>{counts.get('SUGGEST', 0) + counts.get('APPLIED', 0)}</b><span>candidates {'awaiting a decision' if suggest else 'applied'}</span></div>
<div class="kpi"><b>{sum(v for k, v in counts.items() if k.startswith('REJECTED'))}</b><span>refused by the gates</span></div>
</div>
{no_ref}{banner}
<h2>Final molecule ({E(final_gb.name)}{', candidates not applied' if suggest else ''})</h2>
<div class="card"><div class="legend"><span><i style="background:var(--cds)"></i>CDS</span>
<span><i style="background:var(--rrna)"></i>rRNA</span><span><i style="background:var(--trna)"></i>tRNA</span>
<span><i style="background:var(--cr)"></i>control region / misc</span>
<span><i style="border:2px solid var(--hl)"></i>CDS {word}</span> · + strand above, − below</div>{''.join(svg)}</div>
<p class="sub">Control region in the final molecule: {E(cr_txt)}</p>
<h2>Local consensus candidates ({lc_dir.name})</h2>
{'<div class="card"><table><thead><tr><th>' + ('apply' if suggest else '') + '</th><th>gene</th><th>trigger</th><th>action</th>'
 '<th>nt annot. → cand.</th><th>internal stops</th><th>N</th><th>ref. identity (%)<br>annot. → cand.</th>'
 '<th>ref. coverage (%)<br>annot. → cand.</th><th>reads in MAFFT</th><th>splice span (input)</th>'
 '<th>warnings</th></tr></thead><tbody>' + ''.join(rows) + '</tbody></table></div>' if rows
 else '<p>No candidates in this run.</p>'}
{_two_base_html(two_base, entries, suggest)}
{export}
<h2>Evidence and alignment against the reference protein</h2>
{''.join(cards) or '<p>No candidates in this run.</p>'}
<h2>Reference proteins</h2>
<p class="sub">From <code>input.reference_gb</code>. When several records carry a gene, the last one
in the file is the one used; the earlier ones are listed as overridden. A partial CDS (&lt; or &gt;)
can make a gene measured against it come out short.</p>
{'<div class="card"><table><thead><tr><th>gene</th><th>accession</th><th>organism</th><th>aa</th>'
 '<th>CDS</th><th>overridden</th></tr></thead><tbody>' + prov_rows + '</tbody></table></div>' if prov_rows
 else '<p>No reference.</p>'}
<h2>CDS QC{' of the current annotation, unrepaired' if suggest else ' of the final molecule'} (06_gene_qc)</h2>
{'<div class="card"><table><thead><tr><th>gene</th><th>coord.</th><th>nt</th><th>aa</th><th>internal stops</th>'
 '<th>terminal stop</th><th>status</th><th>comment</th></tr></thead><tbody>' + ''.join(qrows) + '</tbody></table></div>'
 if qrows else '<p>No QC table.</p>'}
<p class="sub">● = CDS with a {word} candidate. QC coordinates are those of the rotated molecule.</p>
<h2>Files</h2><ul class="paths">
<li>Annotation {'the apply would edit' if suggest else 'before repair'}: <code>{E(str(root / '04_refinement' / 'refined.gb'))}</code></li>
<li>Final molecule: <code>{E(str(final_gb))}</code></li>
<li>Candidates per gene: <code>{E(str(lc_dir))}/&lt;GENE&gt;/&lt;GENE&gt;_candidate.fa</code></li>
<li>Audit log: <code>{E(str(lc_dir / 'audit_log.jsonl'))}</code></li></ul>
</main></body></html>"""
    out = root / report_filename(config)
    out.write_text(page, encoding="utf-8")
    return out
