#!/usr/bin/env python3
"""Standalone test: QC, reference loading and export read a CDS the same way.

/codon_start and the reference's own /transl_table were honoured by the finalizer
only, so the QC reported no stop on a complete CDS and the reference protein came
out shifted or in the wrong code; a stale /transl_except survived the export.
No external tool needed.
"""
import sys
import tempfile
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from mitocurator.final_molecule_preparation import run_final_molecule_preparation
from mitocurator.gene_qc import summarize_features
from mitocurator.local_consensus import _load_ref_proteins
from mitocurator.refinement import _load_ref_proteins as _refinement_proteins

fails = []


def check(name, ok, detail=""):
    print(f"{'OK  ' if ok else 'FAIL'} {name}" + ("" if ok else f"  {detail}"))
    if not ok:
        fails.append(name)


def record(seq, **quals):
    rec = SeqRecord(Seq(seq), id="ref.1", name="ref",
                    annotations={"molecule_type": "DNA"})
    rec.features = [SeqFeature(FeatureLocation(0, len(seq), strand=1), type="CDS",
                               qualifiers={k: [v] for k, v in quals.items()})]
    return rec


# one base before the first codon; TGA is Trp in code 5 and a stop in code 1
rec = record("A" + "ATGTGATAA", gene="ND3", codon_start="2", transl_table="5")
row = summarize_features(rec, 5).iloc[0]
check("QC reads from codon_start",
      row["terminal_stop"] == "yes" and row["internal_stop_count"] == 0
      and row["multiple_of_three"] == "yes", row.to_dict())

with tempfile.TemporaryDirectory() as d:
    d = Path(d)
    ref = d / "ref.gb"
    SeqIO.write(rec, ref, "genbank")
    for label, loader in (("local consensus", _load_ref_proteins),
                          ("refinement", _refinement_proteins)):
        got = loader(ref, 1)["ND3"].rstrip("*")
        check(f"{label} loads the reference with its own phase and code", got == "MW", got)

    stale = record("ATGTGATAA", gene="ND3", transl_except="(pos:100,aa:TERM)")
    src = d / "in.gb"
    SeqIO.write(stale, src, "genbank")
    out = run_final_molecule_preparation(
        {"project": {"genetic_code": 5, "gb_division": "INV"}}, src, d / "out")
    cds = next(f for f in SeqIO.read(out, "genbank").features if f.type == "CDS")
    check("a stale /transl_except is not exported", "transl_except" not in cds.qualifiers,
          cds.qualifiers.get("transl_except"))

print(f"\n{len(fails)} failure(s)")
sys.exit(1 if fails else 0)
