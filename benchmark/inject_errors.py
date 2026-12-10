#!/usr/bin/env python3
"""E1 — inject CDS errors into a truth mitogenome and write the answer key (TSV).

The truth V carries no annotation of its own, so the CDS positions come from one or
more annotations of V (--cds-gb, e.g. MitoFinder and MITOS2). A position is eligible
for gene G only if every annotation calls it G's CDS and no annotation puts another
feature (CDS, tRNA, rRNA) on it. These coordinates are used only here and in the
evaluation; they never reach the pipeline.

At most one error per CDS. Classes are drawn without replacement while n <= 7.
"""
from __future__ import annotations

import argparse
import random
from pathlib import Path

from Bio import SeqIO
from Bio.Data import CodonTable
from Bio.Seq import Seq

CLASSES = ["hp_indel", "nonhp_indel", "stop_subst", "del_5prime",
           "stop_terminal", "gene_removed", "n_stretch"]
FEATURE_TYPES = ("CDS", "tRNA", "rRNA")


def norm(name: str) -> str:
    u = name.upper().replace("NAD", "ND").replace("COB", "CYTB")
    return {"COI": "COX1", "COII": "COX2", "COIII": "COX3"}.get(u, u)


def load_annotation(path: Path):
    rec = SeqIO.read(str(path), "genbank")
    cds, others = {}, []
    for f in rec.features:
        if f.type not in FEATURE_TYPES:
            continue
        name = f.qualifiers.get("gene", f.qualifiers.get("product", ["?"]))[0]
        pos = {int(p) for p in f.location}
        if f.type == "CDS":
            cds[norm(name)] = (pos, f.location.strand, int(f.location.start), int(f.location.end))
        others.append((f.type, norm(name), pos))
    return str(rec.seq).upper(), cds, others


def eligible_positions(annotations):
    genes = set.intersection(*(set(a[1]) for a in annotations))
    out = {}
    for g in sorted(genes):
        pos = set.intersection(*(a[1][g][0] for a in annotations))
        for _, cds, others in annotations:
            for ftype, name, p in others:
                if not (ftype == "CDS" and name == g):
                    pos -= p
        strands = {a[1][g][1] for a in annotations}
        if pos and len(strands) == 1:
            out[g] = (pos, strands.pop())
    return out


def boundaries_agree(annotations, g):
    return len({(a[1][g][2], a[1][g][3]) for a in annotations}) == 1


def gene_overlaps(annotations, g):
    for _, cds, others in annotations:
        gpos = cds[g][0]
        if any(gpos & p for ftype, name, p in others if not (ftype == "CDS" and name == g)):
            return True
    return False


def run_length(seq, i):
    b, a, z = seq[i], i, i
    while a > 0 and seq[a - 1] == b:
        a -= 1
    while z < len(seq) - 1 and seq[z + 1] == b:
        z += 1
    return a, z + 1


def propose(cls, g, seq, annotations, elig, code, rng):
    """Return (start, end, alt) in V coordinates, '+' strand, or None if infeasible."""
    pos, strand = elig[g]
    _, _, s0, e0 = annotations[0][1][g]
    table = CodonTable.unambiguous_dna_by_id[code]
    comp = {"A": "T", "C": "G", "G": "C", "T": "A"}

    def oriented(i):  # CDS-orientation offset of V position i
        return i - s0 if strand == 1 else e0 - 1 - i

    if cls == "hp_indel":
        runs = set()
        for i in pos:
            a, z = run_length(seq, i)
            if z - a >= 4 and all(k in pos for k in range(a, z)):
                runs.add((a, z))
        if not runs:
            return None
        a, z = rng.choice(sorted(runs))
        return (a, a + 1, "") if rng.random() < 0.5 else (a, a, seq[a])
    if cls == "nonhp_indel":
        cand = [i for i in pos if 0 < i < len(seq) - 1 and seq[i - 1] != seq[i] != seq[i + 1]
                and (i - 1) in pos and (i + 1) in pos]
        if not cand:
            return None
        i = rng.choice(sorted(cand))
        if rng.random() < 0.5:
            return (i, i + 1, "")
        alt = rng.choice([b for b in "ACGT" if b not in (seq[i - 1], seq[i])])
        return (i, i, alt)
    if cls == "stop_subst":
        cds_len = e0 - s0
        opts = []
        for i in pos:
            off = oriented(i)
            if off < 3 or off >= cds_len - 3:
                continue
            cstart = off - off % 3
            vpos = [s0 + cstart + k if strand == 1 else e0 - 1 - (cstart + k) for k in range(3)]
            if not all(v in pos for v in vpos):
                continue
            codon = "".join(seq[v] if strand == 1 else comp[seq[v]] for v in vpos)
            for b in "ACGT":
                if b == codon[off % 3]:
                    continue
                new = codon[:off % 3] + b + codon[off % 3 + 1:]
                if new in table.stop_codons:
                    opts.append((i, b if strand == 1 else comp[b]))
        if not opts:
            return None
        i, alt = rng.choice(sorted(opts))
        return (i, i + 1, alt)
    if cls == "del_5prime":
        if not boundaries_agree(annotations, g):
            return None
        cand = [i for i in pos if oriented(i) < 9]
        if not cand:
            return None
        i = rng.choice(sorted(cand))
        return (i, i + 1, "")
    if cls == "stop_terminal":
        if not boundaries_agree(annotations, g):
            return None
        last = seq[e0 - 3:e0] if strand == 1 else str(Seq(seq[s0:s0 + 3]).reverse_complement())
        if last not in table.stop_codons:
            return None
        k = rng.choice([1, 2, 3])  # TAA -> TA, T, or absent
        span = range(e0 - k, e0) if strand == 1 else range(s0, s0 + k)
        if not all(v in pos for v in span):
            return None
        # The bases after the gene slide into the codon: if they rebuild a stop
        # (TAA minus its last A, followed by an A) the CDS is unchanged and the
        # error lands outside it.
        if strand == 1:
            rebuilt = seq[e0 - 3:e0 - k] + seq[e0:e0 + k]
        else:
            rebuilt = str(Seq(seq[s0 - k:s0] + seq[s0 + k:s0 + 3]).reverse_complement())
        if rebuilt in table.stop_codons:
            return None
        return (span[0], span[-1] + 1, "")
    if cls == "gene_removed":
        if not boundaries_agree(annotations, g) or gene_overlaps(annotations, g):
            return None
        return (s0, e0, "")
    if cls == "n_stretch":
        length = rng.randint(50, 200)
        cand = [i for i in pos if all(k in pos for k in range(i, i + length))]
        if not cand:
            return None
        i = rng.choice(sorted(cand))
        return (i, i + length, "N" * length)
    raise ValueError(cls)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cds-gb", nargs="+", required=True, type=Path,
                    help="annotations of the truth V (same sequence in all)")
    ap.add_argument("--n-errors", type=int, required=True)
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--genetic-code", type=int, required=True)
    ap.add_argument("--seq-id", default="Vprime")
    ap.add_argument("--out-fasta", type=Path, required=True)
    ap.add_argument("--out-tsv", type=Path, required=True)
    a = ap.parse_args()

    annotations = [load_annotation(p) for p in a.cds_gb]
    seq = annotations[0][0]
    if any(x[0] != seq for x in annotations):
        raise SystemExit("--cds-gb files do not share the same sequence")
    elig = eligible_positions(annotations)
    rng = random.Random(a.seed)

    # Which genes can take each class (gene_removed: boundaries all annotations
    # agree on and no overlap; stop_terminal: a stop whose deletion does not rebuild
    # itself). Some classes draw inside propose, so a pair counts if any of TRIES
    # draws fits; probed with its own generator so the draw below is not disturbed.
    TRIES = 20
    probe = random.Random(0)
    can = {c: {g for g in elig
               if any(propose(c, g, seq, annotations, elig, a.genetic_code, probe)
                      for _ in range(TRIES))}
           for c in CLASSES}

    def match(cls_list, gene_order):
        """One gene per class, by augmenting paths; gene -> index, or None."""
        owner = {}

        def place(i, seen):
            for g in gene_order:
                if g in can[cls_list[i]] and g not in seen:
                    seen.add(g)
                    if g not in owner or place(owner[g], seen):
                        owner[g] = i
                        return True
            return False

        return owner if all(place(i, set()) for i in range(len(cls_list))) else None

    if a.n_errors <= len(CLASSES):
        # Only classes some gene can take (V. berus has no gene for stop_terminal:
        # its complete stops lie in overlaps).
        # With every class viable the list is CLASSES and the draw is unchanged.
        classes = rng.sample([c for c in CLASSES if can[c]], a.n_errors)
    else:
        # With replacement, capped: a class that would leave the draw with no way of
        # giving each error its own gene is drawn again (density 10 asked for 5
        # stop_terminal in B. terrestris, which has 4 genes for it, and for
        # gene_removed and stop_terminal over the same genes).
        classes = []
        while len(classes) < a.n_errors:
            c = rng.choice(CLASSES)
            if match(classes + [c], sorted(elig)) is not None:
                classes.append(c)
    genes = list(elig)
    rng.shuffle(genes)

    def assign(order):
        edits = []
        for cls in order:
            for g in genes:
                if any(e["gene"] == g for e in edits):
                    continue
                prop = propose(cls, g, seq, annotations, elig, a.genetic_code, rng)
                if prop:
                    start, end, alt = prop
                    edits.append({"gene": g, "class": cls, "start": start, "end": end, "alt": alt})
                    break
            else:
                return None
        return edits

    edits = assign(classes)
    if edits is None:
        # A class that fits few genes, drawn late, finds them already taken (density
        # 10 in B. terrestris and Pangasianodon). Same classes, one gene each from
        # match(); positions are then drawn as above.
        owner = match(classes, genes)
        if owner is None:
            raise SystemExit(f"no assignment of genes fits classes {classes}")
        edits = []
        for g, i in sorted(owner.items(), key=lambda x: x[1]):
            prop = next((p for p in (propose(classes[i], g, seq, annotations, elig,
                                             a.genetic_code, rng) for _ in range(TRIES)) if p), None)
            if not prop:
                raise SystemExit(f"{g} could not take class {classes[i]}")
            start, end, alt = prop
            edits.append({"gene": g, "class": classes[i], "start": start, "end": end, "alt": alt})

    new = seq
    for e in sorted(edits, key=lambda e: e["start"], reverse=True):
        new = new[:e["start"]] + e["alt"] + new[e["end"]:]

    a.out_fasta.parent.mkdir(parents=True, exist_ok=True)
    a.out_fasta.write_text(f">{a.seq_id}\n{new}\n")
    cols = ["defect_id", "seed", "n_errors", "gene", "strand", "class", "v_start0", "v_end0",
            "ref", "alt", "delta_len", "cds_v_start0", "cds_v_end0"]
    with open(a.out_tsv, "w") as out:
        out.write("\t".join(cols) + "\n")
        for k, e in enumerate(sorted(edits, key=lambda e: e["start"]), 1):
            spans = [x[1][e["gene"]] for x in annotations]
            ref = seq[e["start"]:e["end"]]
            row = [f"D{k}", a.seed, a.n_errors, e["gene"], "+" if elig[e["gene"]][1] == 1 else "-",
                   e["class"], e["start"], e["end"], ref or "-", e["alt"] or "-",
                   len(e["alt"]) - len(ref), min(s[2] for s in spans), max(s[3] for s in spans)]
            out.write("\t".join(map(str, row)) + "\n")
    print(f"{len(edits)} errors -> {a.out_fasta} ({len(seq)} -> {len(new)} bp); key: {a.out_tsv}")


if __name__ == "__main__":
    main()
