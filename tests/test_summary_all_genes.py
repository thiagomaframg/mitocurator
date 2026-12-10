#!/usr/bin/env python3
"""Standalone test: summary.tsv lists every gene the run evaluated.

summary.tsv used to get a row only for genes that reached the end of the repair
loop. A gene that left early — no reference protein, no reads, refused before the
splice — had an audit entry but no row, and when every gene left early the file
was not written at all. report._last_run_entries reads the run's genes from that
file, so a report built after the run said "No candidates" and "0 refused" for a
sample where 11 genes had been evaluated and refused.

Two genes absent from the reference (the earliest exit) and no reads: both must
be in summary.tsv, and the report must find both entries.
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
from mitocurator import report
from mitocurator.local_consensus import repair_cds_local_consensus

failures = []


def check(label, cond, got):
    print(f"{'OK  ' if cond else 'FAIL'} {label}: {got}")
    if not cond:
        failures.append(label)


tmp = Path(tempfile.mkdtemp(prefix="summary_"))
seq = "ATG" + "GCT" * 199 + "TAA"

ref = SeqRecord(Seq(seq), id="ref", annotations={"molecule_type": "DNA"})
ref.features.append(SeqFeature(FeatureLocation(0, len(seq), strand=1), type="CDS",
                               qualifiers={"gene": ["COX1"]}))
ref_gb = tmp / "ref.gb"
SeqIO.write(ref, str(ref_gb), "genbank")

record = SeqRecord(Seq(seq * 2), id="asm", annotations={"molecule_type": "DNA"})
problems = [
    {"gene": "ND5", "old_start": 1, "old_end": 600, "old_strand": "+",
     "old_internal_stop_count": 1, "problem_reason": "INTERNAL_STOP"},
    {"gene": "ND4", "old_start": 601, "old_end": 1200, "old_strand": "+",
     "old_internal_stop_count": 0, "problem_reason": "COORD_SHIFT"},
]
config = {
    "project": {"name": "summary", "genetic_code": 5},
    "input": {"reference_gb": str(ref_gb)},
    "output": {"outdir": str(tmp)},
    "reads": {"technology": "hifi"},
}
entries = repair_cds_local_consensus(config, record, problems, tmp, mode="suggest")
check("both genes skipped early",
      sorted((e["gene"], e["action"]) for e in entries)
      == [("ND4", "SKIPPED_NO_REFERENCE"), ("ND5", "SKIPPED_NO_REFERENCE")],
      [(e["gene"], e["action"]) for e in entries])

summ = tmp / "05_local_consensus" / "summary.tsv"
check("summary.tsv written", summ.exists(), summ)
if summ.exists():
    df = pd.read_csv(summ, sep="\t")
    check("one row per evaluated gene", sorted(df["gene"]) == ["ND4", "ND5"],
          df[["gene", "problem", "action"]].to_dict("records"))

got = report._last_run_entries(tmp / "05_local_consensus")
check("report finds the run's entries", sorted(a["gene"] for a in got) == ["ND4", "ND5"],
      [a["gene"] for a in got])

print(f"\n{'TEST OK' if not failures else 'TEST FAILED'}")
sys.exit(len(failures) > 0)
