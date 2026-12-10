#!/usr/bin/env python3
"""Standalone test: the expected CDS set comes from input.reference_gb.

Nematodes have no ATP8. With a reference that does not annotate it, the sample's
missing ATP8 must not become a missing gene to repair: expected_gene_set.tsv
reports it NOT_IN_REFERENCE and missing_gene_candidates.tsv has no ATP8 row
(before, the intergenic ORF scan proposed ATP8 candidates with no protein to
check them, and local_consensus logged them SKIPPED_NO_REFERENCE).

Criterion: reference without ATP8 -> NOT_IN_REFERENCE, no candidate; reference
with ATP8, also when annotated as "ATPase 8" -> MISSING, as before; no
reference -> all 13 expected.
"""
import sys
import tempfile
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

sys.path.insert(0, str(Path(__file__).parent.parent))
from mitocurator.refinement import refine_annotation

GENES = ["ATP6", "ATP8", "COX1", "COX2", "COX3", "CYTB", "ND1", "ND2", "ND3",
         "ND4", "ND4L", "ND5", "ND6"]
SPACER = "T" * 30


def orf(i):
    # A distinct ORF per gene, so tblastn of one protein does not hit the others.
    codons = ["GCT", "CGT", "AAT", "GAT", "TGT", "CAA", "GAA", "GGT", "CAT", "ATT",
              "CTT", "AAA", "TTT", "CCT"]
    return "ATG" + "".join(codons[(i + k) % len(codons)] for k in range(40)) + "TAA"


def gb(path, drop=None, rename=None):
    seq, feats = "", []
    for i, g in enumerate(GENES):
        if g == drop:
            continue
        a = len(seq)
        seq += orf(i) + SPACER
        name = (rename or {}).get(g, g)
        feats.append(SeqFeature(FeatureLocation(a, a + len(orf(i)), strand=1), type="CDS",
                                qualifiers={"gene": [name], "transl_table": ["5"]}))
    r = SeqRecord(Seq(seq), id="t", name="t", description="synthetic mitochondrion",
                  annotations={"molecule_type": "DNA"}, features=feats)
    SeqIO.write(r, str(path), "genbank")
    return path


failures = []


def check(label, cond, got):
    print(f"{'OK  ' if cond else 'FAIL'} {label}: {got}")
    if not cond:
        failures.append(label)


def run(tmp, ref):
    sample = gb(tmp / "sample.gb", drop="ATP8")
    cfg = {"project": {"genetic_code": 5},
           "input": {"reference_gb": str(ref) if ref else None},
           "refinement": {"annotate_at_rich": False,
                          "find_cds_refinement_candidates": False}}
    out = tmp / "ref_out"
    refine_annotation(cfg, sample, out)
    exp = pd.read_csv(out / "expected_gene_set.tsv", sep="\t").set_index("gene")
    miss = pd.read_csv(out / "missing_gene_candidates.tsv", sep="\t")
    return exp.loc["ATP8", "status"], (miss["gene"] == "ATP8").sum(), \
        int((exp["type"] == "CDS").sum())


with tempfile.TemporaryDirectory() as d:
    tmp = Path(d)
    status, n, n_cds = run(tmp, gb(tmp / "nematode_like.gb", drop="ATP8"))
    check("reference without ATP8: not expected", status == "NOT_IN_REFERENCE", status)
    check("reference without ATP8: no ATP8 candidate to repair", n == 0, n)
    check("the 13 rows are still written", n_cds == 13, n_cds)

    status, n, _ = run(tmp, gb(tmp / "insect_like.gb"))
    check("reference with ATP8: missing, as before", status == "MISSING", status)

    status, _, _ = run(tmp, gb(tmp / "atpase.gb", rename={"ATP8": "ATPase 8"}))
    check("'ATPase 8' in the reference counts as ATP8", status == "MISSING", status)

    status, _, _ = run(tmp, None)
    check("no reference: all 13 expected", status == "MISSING", status)

print(f"\n{'TEST OK' if not failures else 'TEST FAILED'}")
sys.exit(len(failures) > 0)
