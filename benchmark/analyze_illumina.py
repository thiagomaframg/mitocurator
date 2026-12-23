#!/usr/bin/env python3
"""Illumina repair: the three acceptance criteria, fixed before the runs, and the descriptive tables.

usage: analyze_illumina.py <dataset_dir> [<dataset_dir> ...]

Each <dataset_dir> is one written by e6_case.sh with ARMS=off, named <species>_<technology>, with its 41 cases.
  1  species with HiFi: defective CDS restored exactly with Illumina, at most 5 points below HiFi
  2  each species: CDS with a repair applied from Illumina, at least 95 % matching the truth
  3  each species: no intact CDS altered in the error-free control
"""
import sys
from pathlib import Path

import pandas as pd

from analyze_e6 import CASES, wilson  # same directory


def load(d):
    rows = []
    for f in sorted((d / "e1" / "eval_off").glob("*.genome.tsv")):
        lab = f.name[:-len(".genome.tsv")]
        species, tech = d.name.rsplit("_", 1)
        rows.append(pd.read_csv(f.with_name(f"{lab}.tsv"), sep="\t", dtype=str).assign(
            species=species, tech=tech, case=lab, density=int(lab.split("_")[1][1:])))
    return pd.concat(rows)


def pct(x):
    return f"{int(x.sum())}/{len(x)} = {100 * x.mean():.1f} % {wilson(x.sum(), len(x))}" if len(x) else "0/0"


def main():
    dirs = [Path(d).resolve() for d in sys.argv[1:]]
    if not dirs:
        sys.exit(__doc__)
    g = pd.concat(load(d) for d in dirs)
    g["applied"] = g.actions.str.split(";").apply(lambda x: "APPLIED" in x)
    g["restored"] = g.gene_span_restored == "True"
    g["identical"] = g.repair == "identical"
    g["was_detected"] = g.detected == "True"
    g["altered"] = g.false_repair == "True"
    n = g.groupby(["species", "tech"]).case.nunique()
    print(n.to_string(), "\n")
    ok = [bool((n == CASES).all())]
    dfc = g[g.defect_id != "-"]
    for sp, t in g.groupby("species"):
        ill, d = t[t.tech == "illumina"], dfc[dfc.species == sp]
        rate = d.groupby("tech").identical.mean() * 100
        if "hifi" in rate:
            diff = rate["illumina"] - rate["hifi"]
            ok.append(diff >= -5)
            print(f"{'PASS' if ok[-1] else 'FAIL'}  1 {sp}: Illumina - HiFi = {diff:+.1f} points")
        ap = ill[ill.applied].restored
        ok.append(len(ap) > 0 and ap.mean() >= 0.95)
        print(f"{'PASS' if ok[-1] else 'FAIL'}  2 {sp}: {pct(ap)}")
        ctrl = ill[(ill.density == 0) & ill.altered].gene.tolist()
        ok.append(not ctrl)
        print(f"{'PASS' if ok[-1] else 'FAIL'}  3 {sp}: {', '.join(ctrl) or 'none altered'}")
    print("VERDICT:", "validated" if all(ok) else "NOT validated or incomplete")

    for by in ([], ["class"], ["density"]):
        print(f"\n== defective CDS by {' x '.join(['species', 'tech'] + by)}")
        for k, t in dfc.groupby(["species", "tech"] + by):
            print("\t".join(map(str, k)), "identical", pct(t.identical), "detected", int(t.was_detected.sum()),
                  "applied", int(t.applied.sum()), "applied not identical", int((t.applied & ~t.restored).sum()),
                  sep="\t")
    print("\n== intact CDS altered, all cases")
    for k, t in g[g.defect_id == "-"].groupby(["species", "tech"]):
        print("\t".join(k), pct(t.altered), t[t.altered].gene.value_counts().to_dict(), sep="\t")
    print("\n== actions of the defective CDS not restored")
    print(dfc[~dfc.identical].groupby(["species", "tech", "class", "actions"]).size().to_string())


if __name__ == "__main__":
    main()
