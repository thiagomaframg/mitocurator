#!/usr/bin/env python3
"""Corrected truth V* from the reads: vstar_scan.py <V.fasta> <hifi.fastq.gz> <ont.fastq.gz | -> <outdir>

Candidate = allele (substitution, insertion or deletion) in >= 90 % of >= 20 HiFi reads.
Applied if ONT carries the same allele in >= 50 % of its reads; an indel of the base of a
homopolymer (run >= 3) is decided by HiFi alone, and
so is every allele when there is no ONT (-). The molecule is circular: V is also
scanned rotated by half, and each position is read from the copy where it is central.
Writes corrections_scan.tsv, Vstar.fasta and depth.tsv (aligned bases / length of V).
"""
import collections
import re
import subprocess
import sys
from pathlib import Path

PRESET = {"hifi": "map-hifi", "ont": "map-ont"}
MIN_DEPTH, HIFI_FRAC, ONT_FRAC = 20, 0.90, 0.50


def parse(bases):
    """Counts of alleles in one mpileup base column (ref match is '.' or ',')."""
    c, i = collections.Counter(), 0
    while i < len(bases):
        x = bases[i]
        if x == "^":
            i += 2
        elif x in "+-":
            m = re.match(r"\d+", bases[i + 1:])
            n = int(m.group())
            s = i + 1 + len(m.group())
            c[x + bases[s:s + n].upper()] += 1
            i = s + n
        else:
            if x.upper() in "ACGTN":
                c[x.upper()] += 1
            i += 1
    return c


def pileup(seq, reads, tech, work):
    """{pos0: (depth, alleles)} and the aligned bases, reads mapped to seq."""
    ref = work / "ref.fasta"
    ref.write_text(f">V\n{seq}\n")
    bam = work / "aln.bam"
    subprocess.run(f"minimap2 -a --sam-hit-only -x {PRESET[tech]} -t 32 {ref} {reads} 2> {work}/mm.log "
                   f"| samtools sort -@ 8 -o {bam} - 2>> {work}/mm.log", shell=True, check=True)
    out = subprocess.run(["samtools", "mpileup", "-aa", "-B", "-Q", "0", "-d", "0", "-f", str(ref), str(bam)],
                         capture_output=True, text=True, check=True).stdout
    col, aligned = {}, 0
    for line in out.splitlines():
        f = line.split("\t")
        depth = int(f[3])
        aligned += depth
        col[int(f[1]) - 1] = (depth, parse(f[4]) if depth else collections.Counter())
    bam.unlink()
    return col, aligned


def circular_pileup(v, reads, tech, work):
    n, h = len(v), len(v) // 2
    a, aligned = pileup(v, reads, tech, work)
    b, _ = pileup(v[h:] + v[:h], reads, tech, work)
    return {p: a[p] if n // 4 <= p < 3 * n // 4 else b[(p - h) % n] for p in range(n)}, aligned / n


def homopolymer(v, pos, allele):
    s = allele[1:]
    if len(set(s)) != 1:
        return False
    n = len(v)
    i = (pos + 1) % n if allele[0] == "-" or v[(pos + 1) % n] == s[0] else pos
    if v[i] != s[0]:
        return False
    a = z = i
    while z - a + 1 < n and v[(a - 1) % n] == s[0]:
        a -= 1
    while z - a + 1 < n and v[(z + 1) % n] == s[0]:
        z += 1
    return z - a + 1 >= 3


def apply_corrections(v, rows):
    """v with the accepted alleles of rows, (pos0, allele, ..., accepted), applied from the end."""
    new, head = v, 0  # head: bases a deletion across the origin removes from the start
    for p, allele, *_, ok in sorted(rows, reverse=True):
        if not ok:
            continue
        if allele[0] == "+":
            new = new[:p + 1] + allele[1:] + new[p + 1:]
        elif allele[0] == "-":
            head = max(head, p + len(allele) - len(v))
            new = new[:p + 1] + new[p + len(allele):]
        else:
            new = new[:p] + allele + new[p + 1:]
    return new[head:]


def main():
    vfa, hifi, ont, out = sys.argv[1], sys.argv[2], sys.argv[3], Path(sys.argv[4])
    out.mkdir(parents=True, exist_ok=True)
    work = out / "work"
    work.mkdir(exist_ok=True)
    v = "".join(Path(vfa).read_text().split("\n")[1:]).upper()
    cols, depth = {}, {}
    cols["ont"] = {p: (0, collections.Counter()) for p in range(len(v))}
    for tech, reads in (("hifi", hifi), ("ont", ont)):
        if reads != "-":
            cols[tech], depth[tech] = circular_pileup(v, reads, tech, work)
    (out / "depth.tsv").write_text("".join(f"{t}\t{d:.1f}\n" for t, d in depth.items()))

    rows = []
    for p in range(len(v)):
        d, c = cols["hifi"][p]
        for allele, k in c.items():
            if d < MIN_DEPTH or k / d < HIFI_FRAC or allele in (v[p], "N"):
                continue
            od, oc = cols["ont"][p]
            hp = allele[0] in "+-" and homopolymer(v, p, allele)
            ok = ont == "-" or hp or (od > 0 and oc[allele] / od >= ONT_FRAC)
            rows.append((p, allele, k, d, round(k / d, 2), oc[allele], od,
                         round(oc[allele] / od, 2) if od else 0, hp, ok))

    new = apply_corrections(v, rows)
    head = "pos1\tallele\thifi_reads\thifi_depth\thifi_frac\tont_reads\tont_depth\tont_frac\thomopolymer\tcorrected"
    (out / "corrections_scan.tsv").write_text(
        head + "\n" + "".join("\t".join(map(str, (r[0] + 1,) + r[1:])) + "\n" for r in rows))
    (out / "Vstar.fasta").write_text(f">Vstar\n{new}\n")
    print(f"{sum(r[-1] for r in rows)}/{len(rows)} corrections; {len(v)} -> {len(new)} bp; depth {depth}")


if __name__ == "__main__":
    main()
