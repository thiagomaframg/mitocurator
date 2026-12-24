#!/usr/bin/env python3
"""E1 — score one MitoCurator run against the truth V and the answer key.

One row per CDS of V: the injected defects plus every untouched gene (false signal /
false repair). Sequence-level criterion: a gene counts as restored when V's gene span
reappears exactly in the final molecule, at its own locus (circular, either strand).
An N the run left at
a site its audit lists with two bases (evidence.two_base_sites) is not an error
when V's base there is one of the site's two alleles: the span is compared with that
base as N, and het_sites_masked counts them. The identity of the annotated CDS is
reported in its own column, strictly and under the T/TA convention (an
incomplete stop T or TA ends the CDS, as MitoCurator writes it). Genome-level numbers go to --out-genome.
"""
from __future__ import annotations

import argparse
import difflib
import json
import re
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq

from inject_errors import load_annotation  # same directory


def rc(s: str) -> str:
    return str(Seq(s).reverse_complement())


def in_circular(sub: str, mol: str) -> bool:
    if not sub or len(sub) > len(mol):
        return False
    dbl = mol + mol[:len(sub) - 1]
    return sub in dbl or rc(sub) in dbl


def find_in_v(seq: str, v: str):
    """0-based [start, end) of seq in V, either strand, or None."""
    for s in (seq, rc(seq)):
        i = (v + v).find(s)
        if i >= 0:
            return i % len(v), i % len(v) + len(s)
    return None


def het_masked_span(span: str, s0: int, v: str, entries) -> tuple[str, int]:
    """V's span with each two-base site the applied candidate leaves as N.

    The candidate carries N at those sites, so it is placed in V with N as a
    wildcard, on either strand. A site counts only if V's base is one of its alleles.
    """
    applied = next((e for e in reversed(entries) if e.get("action") == "APPLIED"), None)
    ev = (applied or {}).get("evidence", {})
    # heteroplasmic_sites: the name in earlier logs, which listed only the N columns.
    sites = [s for s in ev.get("two_base_sites") or ev.get("heteroplasmic_sites") or []
             if s.get("called", "N") == "N"]
    cand = (applied or {}).get("candidate", {}).get("sequence_nt", "").upper()
    if not sites or not cand:
        return span, 0
    for strand, c in ((1, cand), (-1, rc(cand))):
        m = re.search(c.replace("N", "[ACGT]"), v + v[:len(c) - 1])
        if m:
            break
    else:
        return span, 0
    masked, n = list(span), 0
    for site in sites:
        if site.get("candidate_pos") is None:
            continue
        i = site["candidate_pos"] - 1
        vpos = (m.start() + i if strand == 1 else m.start() + len(c) - 1 - i) % len(v)
        base = v[vpos] if strand == 1 else rc(v[vpos])
        if base in site["base_counts"] and 0 <= vpos - s0 < len(span):
            masked[vpos - s0] = "N"
            n += 1
    return "".join(masked), n


def same_cds_tstop(nt: str, truths: set, code: int | None = None) -> bool:
    """CDS equal to a truth CDS once both follow the T/TA convention: an output that
    ends in an incomplete stop T/TA matches a truth that goes on from it, by at most
    14 nt, to the first full stop codon in frame, or one that ends just before it.
    Any other difference stays a difference. Without `code` only the length is checked."""
    if nt in truths:
        return True
    k = len(nt) % 3
    if not ((k == 1 and nt.endswith("T")) or (k == 2 and nt.endswith("TA"))):
        return False

    def extends(t: str) -> bool:
        if not t.startswith(nt) or len(t) - len(nt) > 14:
            return False
        if code is None:
            return True
        tail = str(Seq(t[len(nt) - k:]).translate(table=code))
        return (len(t) - len(nt) + k) % 3 == 0 and tail.find("*") == len(tail) - 1

    return any(t == nt[:-k] or extends(t) for t in truths)


def output_cds(gb: Path, code: int):
    rec = SeqIO.read(str(gb), "genbank")
    out = {}
    for f in rec.features:
        if f.type == "CDS":
            g = load_name(f)
            nt = str(f.extract(rec.seq)).upper()
            aa = str(Seq(nt[: len(nt) - len(nt) % 3]).translate(table=code))
            out[g] = (nt, aa.rstrip("*").count("*"))
    return str(rec.seq).upper(), out


def load_name(f):
    from inject_errors import norm
    return norm(f.qualifiers.get("gene", f.qualifiers.get("product", ["?"]))[0])


def align_to_truth(v: str, mol: str):
    """(off, molecule, ops): the molecule on V's strand starting at an anchor that V
    holds at off, and the edit script against V rotated to start there too, in the
    coordinates of that rotated V. None without an anchor.

    The anchor is an exact 50-mer that occurs once in V and once in the molecule
    (both strands, circular): an anchor inside a tandem repeat would put the origin
    on the wrong copy. Both sequences are cut there, so an indel before the anchor
    in V does not move the origin. dnadiff was dropped because it splits the
    alignment inside the repetitive control region and hides indels at the
    breakpoints.
    """
    def count(s, k):
        ss = s + s[:len(k) - 1]
        n, i = 0, ss.find(k)
        while i >= 0:
            n += 1
            i = ss.find(k, i + 1)
        return n

    for off in range(0, len(v) - 50, 500):
        anchor = v[off:off + 50]
        if count(v, anchor) + count(rc(v), anchor) != 1 or \
                count(mol, anchor) + count(rc(mol), anchor) != 1:
            continue
        for m in (mol, rc(mol)):
            i = (m + m).find(anchor)
            if i >= 0:
                rot = m[i % len(m):] + m[:i % len(m)]
                ops = difflib.SequenceMatcher(None, v[off:] + v[:off], rot,
                                              autojunk=False).get_opcodes()
                return off, rot, [(op, i1, i2, rot[j1:j2])
                                  for op, i1, i2, j1, j2 in ops if op != "equal"]
    return None


def edits_vs_truth(v: str, mol: str):
    """Edit script of the molecule against V, in V coordinates; None without an anchor."""
    aligned = align_to_truth(v, mol)
    if aligned is None:
        return None
    off, _, ops = aligned
    edits = []
    for op, i1, i2, alt in ops:
        a = i1 + off - (len(v) if i1 + off > len(v) else 0)
        b = a + (i2 - i1)
        if b <= len(v):
            edits.append((op, a, b, alt))
        else:  # across V's origin
            edits += [(op, a, len(v), alt), ("delete", 0, b - len(v), "")]
    return sorted(edits, key=lambda x: x[1])


def at_locus(sub: str, s0: int, aligned, n: int) -> bool:
    """True if the molecule holds sub where V's position s0 falls in it: a copy
    elsewhere (duplicated or misassembled stretch) does not restore the gene."""
    off, rot, ops = aligned
    a = (s0 - off) % n
    # An indel in a repeat that reaches the gene start can be placed before it or
    # across it: both placements are the same molecule, so both offsets are tried.
    shifts = {sum(len(alt) - (i2 - i1) for _, i1, i2, alt in ops if before(i1, i2))
              for before in (lambda i1, i2: i2 <= a, lambda i1, i2: i1 <= a, lambda i1, i2: i1 < a)}
    return any((rot + rot)[(a + d) % len(rot):][:len(sub)] == sub for d in shifts)


def edits_outside(edits, windows):
    """Edited V bases (or insertion points) that fall outside every window."""
    n = 0
    for op, i1, i2, alt in edits:
        if op == "insert":  # no base of V is edited: the inserted ones count
            n += 0 if any(a <= i1 < b for a, b in windows) else len(alt)
        else:
            n += sum(1 for p in range(i1, i2) if not any(a <= p < b for a, b in windows))
    return n


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--truth-fasta", type=Path, required=True)
    ap.add_argument("--truth-cds-gb", nargs="+", type=Path, required=True,
                    help="annotations of V; the first one defines each gene's span")
    ap.add_argument("--key", type=Path, required=True)
    ap.add_argument("--run-dir", type=Path, required=True, help="MitoCurator output.outdir")
    ap.add_argument("--genetic-code", type=int, required=True)
    ap.add_argument("--label", required=True, help="e.g. bombus_mitofinder_e5_s1_apply")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--out-genome", type=Path, required=True)
    a = ap.parse_args()

    v = str(next(SeqIO.parse(str(a.truth_fasta), "fasta")).seq).upper()
    annots = [load_annotation(p) for p in a.truth_cds_gb]
    key = pd.read_csv(a.key, sep="\t")
    # No audit log when refinement finds no problem: local consensus is skipped.
    audit_path = a.run_dir / "05_local_consensus" / "audit_log.jsonl"
    audit = [json.loads(line) for line in open(audit_path)] if audit_path.exists() else []
    mol, out_cds = output_cds(a.run_dir / "07_final_molecule" / "final_molecule.gb", a.genetic_code)

    aligned = align_to_truth(v, mol)

    def restored_in(span, s0):
        if aligned is None:  # no anchor, so no locus: anywhere in the molecule
            return in_circular(span, mol)
        return at_locus(span, s0, aligned, len(v))

    rows, windows = [], []
    for g, (pos, strand, s0, e0) in sorted(annots[0][1].items()):
        d = key[key.gene == g]
        d = d.iloc[0] if len(d) else None
        span = v[s0:e0]
        v_cds = {(x[0][x[1][g][2]:x[1][g][3]] if x[1][g][1] == 1 else rc(x[0][x[1][g][2]:x[1][g][3]]))
                 for x in annots if g in x[1]}
        # The truncated-stop note moves no base and has no read evidence: it is not a
        # detection, and must not stand in for the repair's candidate.
        entries = [e for e in audit if e.get("gene") == g
                   and e.get("problem") != "TRUNCATED_STOP_UNANNOTATED"]
        cand = next((e["candidate"] for e in reversed(entries) if e.get("candidate")), None)
        # A candidate refused for its N content is logged without its sequence.
        cand_hit = find_in_v(cand["sequence_nt"].upper(), v) if cand and cand["sequence_nt"] else None
        nt, stops = out_cds.get(g, (None, None))
        restored = restored_in(span, s0)
        n_het = 0
        if not restored:
            masked, n_het = het_masked_span(span, s0, v, entries)
            restored = n_het > 0 and restored_in(masked, s0)
            n_het = n_het if restored else 0
        row = {
            "label": a.label, "gene": g,
            "defect_id": d.defect_id if d is not None else "-",
            "class": d["class"] if d is not None else "none",
            "v_start0": d.v_start0 if d is not None else "-",
            "detected": bool(entries),
            "problems": ";".join(e["problem"] for e in entries) or "-",
            "actions": ";".join(e["action"] for e in entries) or "-",
            "cand_len": cand["length_nt"] if cand else "-",
            "cand_n": cand["sequence_nt"].upper().count("N") if cand and cand["sequence_nt"] else "-",
            "cand_exact_in_V": cand_hit is not None,
            # Overlap, not containment: a removed gene's candidate may lack its stop.
            "cand_covers_defect": (cand_hit is not None and d is not None
                                   and cand_hit[0] <= max(d.v_end0, d.v_start0 + 1) - 1
                                   and d.v_start0 <= cand_hit[1]),
            "out_cds_present": nt is not None,
            "out_cds_len": len(nt) if nt else "-",
            "out_internal_stops": stops if nt else "-",
            "out_cds_identical_V": nt in v_cds if nt else False,
            "out_cds_identical_V_tstop": same_cds_tstop(nt, v_cds, a.genetic_code) if nt else False,
            "gene_span_restored": restored,
            "het_sites_masked": n_het,
        }
        if d is not None:
            windows.append((s0, e0))
            ok_frame = nt is not None and stops == 0 and len(nt) in {len(x) for x in v_cds}
            row["repair"] = ("identical" if restored else "functional" if ok_frame else "not_repaired")
            row["false_repair"] = "-"
        else:
            row["repair"] = "-"
            row["false_repair"] = not restored
        rows.append(row)
    pd.DataFrame(rows).to_csv(a.out, sep="\t", index=False)

    edits = edits_vs_truth(v, mol)
    genome = {
        "label": a.label, "v_len": len(v), "final_len": len(mol),
        "final_identical_to_V": len(mol) == len(v) and in_circular(v, mol),
        "applied_actions": sum(e.get("action") == "APPLIED" for e in audit),
        "edit_blocks": len(edits) if edits is not None else "no_anchor",
        "edited_bases_outside_defect_cds": edits_outside(edits, windows) if edits is not None else "-",
        "edits": ";".join(f"{op}:{i1}-{i2}:{alt or '-'}" if len(alt) <= 20 else f"{op}:{i1}-{i2}:{len(alt)}nt"
                          for op, i1, i2, alt in edits) if edits else "-",
        "tools": json.dumps(audit[0]["tools"]) if audit else "-",
    }
    pd.DataFrame([genome]).to_csv(a.out_genome, sep="\t", index=False)
    print(pd.DataFrame(rows).to_string(index=False))
    print(pd.DataFrame([genome]).T.to_string(header=False))


if __name__ == "__main__":
    main()
