#!/usr/bin/env python3
"""Standalone test for the parts of mitocurator/report.py that decide something.

The page itself is checked by eye. What is checked here is what the page tells
the user and could get wrong without looking wrong:

- which reference record a gene's protein came from. The loader in
  local_consensus takes the last record carrying the gene, silently; the report
  must name that same record, and the ones it overrode, and flag a partial CDS.
- the apply config it writes: the run's own config, mode apply, a new outdir,
  and the placeholder that the page replaces with the genes ticked.
- which audit entries are "this run". audit_log.jsonl is append-only across
  runs, so an entry from an earlier run must not reappear in the report.
- the file name, taken from project.organism.
"""
import json
import sys
import tempfile
from pathlib import Path

import yaml
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import BeforePosition, FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

sys.path.insert(0, str(Path(__file__).parent.parent))
from mitocurator import report
from mitocurator.local_consensus import _load_ref_proteins

CODE = 2
tmp = Path(tempfile.mkdtemp(prefix="report_"))
failures = []


def check(label, cond, got):
    print(f"{'OK  ' if cond else 'FAIL'} {label}: {got}")
    if not cond:
        failures.append(label)


def rec(acc, genes, seq):
    r = SeqRecord(Seq(seq), id=acc, name=acc, description=acc,
                  annotations={"molecule_type": "DNA", "organism": f"org {acc}"})
    for g, (a, b, partial) in genes.items():
        start = BeforePosition(a) if partial else a
        r.features.append(SeqFeature(FeatureLocation(start, b, strand=1), type="CDS",
                                     qualifiers={"gene": [g]}))
    return r


# Two references in the same file, as in the anuran sample: the second record
# overrides the first for COX1; CYTB exists only in the first; the second's ND1 is partial.
s1 = "ATG" + "GCT" * 40 + "TAA"
s2 = "ATG" + "GCC" * 30 + "TGG" * 10 + "TAA"
ref = tmp / "ref.gb"
SeqIO.write([rec("AAA1.1", {"COI": (0, 126, False), "CYTB": (0, 126, False)}, s1),
             rec("BBB2.1", {"COX1": (0, 126, False), "ND1": (3, 126, True)}, s2)],
            ref, "genbank")
prov = report.reference_provenance(ref, CODE)
loader = _load_ref_proteins(ref, CODE)

check("the record the report names is the one the loader uses",
      all(prov[g]["aa"] == loader[g].rstrip("*") for g in loader) and set(prov) == set(loader),
      {g: prov[g]["accession"] for g in prov})
check("COX1 comes from the last record and the first shows as overridden",
      prov["COX1"]["accession"] == "BBB2.1" and prov["COX1"]["overridden"] == ["AAA1.1"],
      prov["COX1"]["overridden"])
check("a partial CDS is flagged", prov["ND1"]["partial"] and not prov["CYTB"]["partial"],
      (prov["ND1"]["partial"], prov["CYTB"]["partial"]))

# Apply config.
cfg = tmp / "config_x_suggest.yaml"
cfg.write_text(yaml.safe_dump({"project": {"name": "x"},
                               "output": {"outdir": "/data/x_suggest_output"},
                               "local_consensus": {"mode": "suggest", "threads": 4}}))
text = report._apply_config_text(cfg, Path("/data/x_suggest_output"))
c = yaml.safe_load(text.replace(report._PLACEHOLDER, "[ND1, CYTB]")
                   .replace(report._IDS_PLACEHOLDER, "[c1a, c2b]")
                   .replace(report._SITES_PLACEHOLDER, "[7160G]"))
check("apply config: mode, new outdir and the lists in place of the placeholders",
      c["local_consensus"] == {"mode": "apply", "threads": 4, "apply_genes": ["ND1", "CYTB"],
                               "approved_candidates": ["c1a", "c2b"],
                               "approved_two_base_sites": ["7160G"]}
      and c["output"]["outdir"] == "/data/x_apply_output",
      (c["local_consensus"], c["output"]["outdir"]))

# Entries of the current run: the log has two runs, the summary only the last.
lc = tmp / "05_local_consensus"
lc.mkdir()
log = [{"gene": "ND5", "action": "SUGGEST", "run": 1},
       {"gene": "ND1", "action": "REJECTED_LOW_IDENTITY", "run": 1},
       {"gene": "ND1", "action": "SUGGEST", "run": 2}]
(lc / "audit_log.jsonl").write_text("".join(json.dumps(x) + "\n" for x in log))
(lc / "summary.tsv").write_text("gene\tproblem\taction\nND1\tCOORD_SHIFT\tSUGGEST\n")
got = report._last_run_entries(lc)
check("only the last entry of the current run's genes",
      [(a["gene"], a["run"]) for a in got] == [("ND1", 2)], got)

# Ambiguous codon in the reference CDS: J (I/L) is not in BLOSUM62.
html = report._alignment_html("MKJLV", "MKILV", "annotation")
check("reference with J aligns instead of raising", "aln" in html, html[:80])

# File name: from project.organism, safe as a path; report.html without one.
for organism, want in (("Genus species", "report_Genus_species.html"),
                       ("Genus cf. species/A 1", "report_Genus_cf._species_A_1.html"),
                       (None, "report.html")):
    got = report.report_filename({"project": {"organism": organism}})
    check(f"file name for {organism!r}", got == want, got)
got = report.report_filename({})
check("file name without a project block", got == "report.html", got)

print(f"\n{'TEST OK' if not failures else 'TEST FAILED'}")
sys.exit(len(failures) > 0)
