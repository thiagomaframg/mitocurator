#!/usr/bin/env python3
"""E1 summary: pool the per-case scores of evaluate.py over the grid.

Reads every <dataset>/e1/eval/<prefix>e<n>_s<seed>_mitofinder_<mode>.tsv (and its
.genome.tsv) under the benchmark root, and writes three tables:

  <out>_by_density.tsv  dataset x density: defects, detected, identical,
                        functional, not repaired (with Wilson 95% CIs on the
                        detected and identical fractions), false repairs among the
                        untouched genes, and edited bases outside the defect CDS.
  <out>_by_class.tsv    dataset x class: the same counts for the injected defects.
  <out>_cases.tsv       one row per case, for checking a number against its run.

Only rows of the given mode are read (apply by default): in suggest nothing is
written, so restored/false_repair only mean something in apply.

usage: summarize_e1.py <benchmark_root> <out_prefix> [--mode apply] [--prefix g_]
"""
from __future__ import annotations

import argparse
import csv
import math
import re
from collections import defaultdict
from pathlib import Path


def wilson(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (round(c - h, 3), round(c + h, 3))


def read_tsv(p: Path) -> list[dict]:
    with open(p) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("root", type=Path)
    ap.add_argument("out", type=str)
    ap.add_argument("--mode", default="apply")
    ap.add_argument("--prefix", default="g_")
    a = ap.parse_args()

    pat = re.compile(rf"^{re.escape(a.prefix)}e(\d+)_s(\d+)_mitofinder_{a.mode}\.tsv$")
    cases = []
    by_d = defaultdict(lambda: defaultdict(int))
    by_c = defaultdict(lambda: defaultdict(int))
    for ev in sorted(a.root.glob("*/e1/eval/*.tsv")):
        m = pat.match(ev.name)
        if not m:
            continue
        ds, n, seed = ev.parts[-4], int(m.group(1)), int(m.group(2))
        rows = read_tsv(ev)
        genome = read_tsv(ev.with_name(ev.name[:-4] + ".genome.tsv"))[0]
        c = {"dataset": ds, "n_errors": n, "seed": seed, "defects": 0, "detected": 0,
             "identical": 0, "functional": 0, "not_repaired": 0, "false_repair": 0,
             "untouched_genes": 0,
             "edited_bases_outside_defect_cds": int(genome["edited_bases_outside_defect_cds"]),
             "final_len": genome["final_len"], "v_len": genome["v_len"]}
        for r in rows:
            if r["defect_id"] != "-":
                c["defects"] += 1
                c["detected"] += r["detected"] == "True"
                c[r["repair"]] += 1
                k = by_c[(ds, r["class"])]
                k["defects"] += 1
                k["detected"] += r["detected"] == "True"
                k[r["repair"]] += 1
            else:
                c["untouched_genes"] += 1
                c["false_repair"] += r["false_repair"] == "True"
        cases.append(c)
        d = by_d[(ds, n)]
        d["cases"] += 1
        for f in ("defects", "detected", "identical", "functional", "not_repaired",
                  "false_repair", "untouched_genes", "edited_bases_outside_defect_cds"):
            d[f] += c[f]

    def write(path, keys, table, key_cols):
        cols = key_cols + ["cases", "defects", "detected", "detected_ci95", "identical",
                           "identical_ci95", "functional", "not_repaired", "false_repair",
                           "untouched_genes", "edited_bases_outside_defect_cds"]
        with open(path, "w") as out:
            out.write("\t".join(cols) + "\n")
            for key in keys:
                t = table[key]
                row = list(key) + [t.get("cases", "-"), t["defects"], t["detected"],
                                   "%s-%s" % wilson(t["detected"], t["defects"]), t["identical"],
                                   "%s-%s" % wilson(t["identical"], t["defects"]),
                                   t["functional"], t["not_repaired"], t.get("false_repair", "-"),
                                   t.get("untouched_genes", "-"),
                                   t.get("edited_bases_outside_defect_cds", "-")]
                out.write("\t".join(map(str, row)) + "\n")

    write(f"{a.out}_by_density.tsv", sorted(by_d), by_d, ["dataset", "n_errors"])
    write(f"{a.out}_by_class.tsv", sorted(by_c), by_c, ["dataset", "class"])
    if cases:
        with open(f"{a.out}_cases.tsv", "w") as out:
            out.write("\t".join(cases[0]) + "\n")
            for c in sorted(cases, key=lambda c: (c["dataset"], c["n_errors"], c["seed"])):
                out.write("\t".join(map(str, c.values())) + "\n")
    print(f"{len(cases)} cases -> {a.out}_by_density.tsv, {a.out}_by_class.tsv, {a.out}_cases.tsv")


if __name__ == "__main__":
    main()
