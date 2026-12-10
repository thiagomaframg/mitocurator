#!/usr/bin/env python3
"""E6: the four acceptance criteria, fixed before the reads were downloaded, and the descriptive tables.

usage: analyze_e6.py <dataset_dir> [<dataset_dir> ...]

Each <dataset_dir> is one written by e6_case.sh, named <species>_<technology>, with its 41 cases.
The candidate (consensus_candidate = rescue_detect) is validated only if all four hold:
  1  defective coding sequences restored exactly: at least 5 points more than with it off, and no
     dataset with fewer
  2  intact coding sequences lost: at most 3 more
  3  coding sequences with a repair applied only with it: at least 95 % matching the truth
  4  error-free controls: no intact coding sequence lost that is not also lost with it off
"""
import math
import sys
from pathlib import Path

import pandas as pd

ARMS = ("off", "rescue_detect")
CASES = 41


def wilson(k, n, z=1.96):
    p = k / n
    c = p + z * z / (2 * n)
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return f"({100 * (c - h) / (1 + z * z / n):.1f}-{100 * (c + h) / (1 + z * z / n):.1f})"


def main():
    dirs = [Path(d).resolve() for d in sys.argv[1:]]
    if not dirs:
        sys.exit(__doc__)
    genes, genomes = [], []
    for d in dirs:
        ds = d.name
        for arm in ARMS:
            for f in sorted((d / "e1" / f"eval_{arm}").glob("*.genome.tsv")):
                lab = f.name[:-len(".genome.tsv")]
                meta = dict(ds=ds, species=ds.rsplit("_", 1)[0], tech=ds.rsplit("_", 1)[1], case=lab,
                            density=int(lab.split("_")[1][1:]), arm=arm)
                genes.append(pd.read_csv(f.with_name(f"{lab}.tsv"), sep="\t", dtype=str).assign(**meta))
                genomes.append(pd.read_csv(f, sep="\t").assign(**meta))
    g = pd.concat(genes)
    m = g[g.arm == "off"].merge(g[g.arm == "rescue_detect"],
                                on=["ds", "species", "tech", "case", "density", "gene"], suffixes=("_off", "_rd"))
    n_cases = m[["ds", "case"]].drop_duplicates().shape[0]
    print(f"cases with both arms: {n_cases} (expected {CASES * len(dirs)})")

    for a in ("off", "rd"):
        m[f"fr_{a}"] = m[f"false_repair_{a}"] == "True"
        m[f"ap_{a}"] = m[f"actions_{a}"].str.split(";").apply(lambda x: "APPLIED" in x)
    dfc = m[m.defect_id_off != "-"].copy()
    for a in ("off", "rd"):
        dfc[a] = dfc[f"repair_{a}"] == "identical"

    gain = 100 * (dfc.rd.sum() - dfc.off.sum()) / len(dfc)
    per_ds = dfc.groupby("ds").rd.sum() - dfc.groupby("ds").off.sum()
    extra_fr = int(m.fr_rd.sum() - m.fr_off.sum())
    new = m[m.ap_rd & ~m.ap_off]
    precision = 100 * (new.gene_span_restored_rd == "True").mean() if len(new) else float("nan")
    ctrl = int((m[m.density == 0].fr_rd & ~m[m.density == 0].fr_off).sum())
    crit = [
        ("1 gain >= 5 points and no dataset negative", gain >= 5 and (per_ds >= 0).all(),
         f"+{gain:.1f} points ({dfc.off.sum()} -> {dfc.rd.sum()} of {len(dfc)}); worst dataset {per_ds.min():+d}"),
        ("2 extra intact CDS lost <= 3", extra_fr <= 3,
         f"{extra_fr:+d} ({m.fr_off.sum()} -> {m.fr_rd.sum()} of {(m.defect_id_off == '-').sum()})"),
        ("3 precision of the added >= 95 %", precision >= 95, f"{precision:.1f} % of {len(new)}"),
        ("4 no extra loss in controls", ctrl == 0, str(ctrl)),
    ]
    for name, ok, detail in crit:
        print(f"{'PASS' if ok else 'FAIL'}  {name}: {detail}")
    complete = n_cases == CASES * len(dirs)
    print("VERDICT:", "validated" if all(c[1] for c in crit) and complete else "NOT validated or incomplete")

    for by in ("tech", "species", "ds", "class_off", "density"):
        print(f"\n== identical restores by {by}")
        for k, t in dfc.groupby(by):
            print(f"{k}\tn={len(t)}\toff {100 * t.off.mean():.1f} {wilson(t.off.sum(), len(t))}"
                  f"\trescue_detect {100 * t.rd.mean():.1f} {wilson(t.rd.sum(), len(t))}")
    gm = pd.concat(genomes)
    gm["outside"] = pd.to_numeric(gm.edited_bases_outside_defect_cds, errors="coerce")
    print("\n== molecules identical to V / bases edited outside defect CDS")
    print(gm.groupby(["arm", "tech"]).agg(identical=("final_identical_to_V", "sum"), n=("case", "size"),
                                          outside=("outside", "sum")))
    print("\nREJECTED_READS_DISAGREE:", int(m.actions_rd.str.contains("REJECTED_READS_DISAGREE").sum()))


if __name__ == "__main__":
    main()
