#!/usr/bin/env python3
"""Standalone test for fetch_reference: the climb and the CDS check, without NCBI.

The four network calls are replaced by stubs; what is under test is the
decision. Against NCBI the subcommand returned, for a stingless bee and for a catfish,
the same references that had been chosen by hand for those samples.

Criterion: the species node with nothing is passed over; at the genus node the
first record (internal stop) is refused with its reason and the second taken; a
UID already tried at a closer node is not fetched again; the GenBank is written
as served; partial, stop-bearing and absent genes are each reported.
"""
import io
import json
import sys
import tempfile
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import AfterPosition, FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

sys.path.insert(0, str(Path(__file__).parent.parent))
from mitocurator import fetch_reference as fr

GENES = ["ATP6", "ATP8", "COX1", "COX2", "COX3", "CYTB", "ND1", "ND2", "ND3",
         "ND4", "ND4L", "ND5", "ND6"]
ORF = "ATG" + "GCT" * 20 + "TAA"
STOP = "ATG" + "GCT" * 5 + "TAA" + "GCT" * 14 + "TAA"   # TAA interno


def gb_text(acc, bad=None, partial=None, drop=None) -> str:
    seq, feats = "", []
    for g in GENES:
        if g == drop or drop == "ALL":
            continue
        s = STOP if g == bad else ORF
        a = len(seq)
        seq += s
        end = AfterPosition(len(seq)) if g == partial else len(seq)
        feats.append(SeqFeature(FeatureLocation(a, end, strand=1), type="CDS",
                                qualifiers={"gene": [g], "transl_table": ["5"]}))
    r = SeqRecord(Seq(seq), id=acc, name=acc.split(".")[0], description=f"{acc} mitochondrion",
                  annotations={"molecule_type": "DNA", "organism": f"org {acc}"}, features=feats)
    h = io.StringIO()
    SeqIO.write(r, h, "genbank")
    return h.getvalue()


failures = []


def check(label, cond, got):
    print(f"{'OK  ' if cond else 'FAIL'} {label}: {got}")
    if not cond:
        failures.append(label)


rec = lambda t: SeqIO.read(io.StringIO(t), "genbank")
check("CDS parcial", fr.cds_check(rec(gb_text("A.1", partial="ND6")), None) == ["ND6 partial"],
      fr.cds_check(rec(gb_text("A.1", partial="ND6")), None))
check("stop interno", fr.cds_check(rec(gb_text("A.1", bad="CYTB")), None)
      == ["CYTB 1 internal stop(s) (code 5)"], fr.cds_check(rec(gb_text("A.1", bad="CYTB")), None))
check("absent gene", fr.cds_check(rec(gb_text("A.1", drop="ATP8")), None) == ["ATP8 absent"],
      fr.cds_check(rec(gb_text("A.1", drop="ATP8")), None))

DB = {"10": gb_text("BAD.1", bad="ND1"), "11": gb_text("GOOD.1")}
fetched = []
fr._PAUSE = 0
fr.resolve_taxid = lambda t: "1"
fr.lineage = lambda t: [("1", "Genus species", "species"), ("2", "Genus", "genus"),
                        ("3", "Family", "family")]
fr.search = lambda t: {"1": [], "2": ["10", "11"], "3": ["10", "11", "12"]}[t]


def fake_fetch(uids):
    fetched.append(list(uids))
    return [DB[u] for u in uids]


fr.fetch_genbank = fake_fetch
out = Path(tempfile.mkdtemp()) / "ref.gb"
prov = fr.fetch_reference("Genus species", out)

check("takes the second record of the genus, does not climb to the family",
      (prov["accession"], prov["found_at_rank"]) == ("GOOD.1", "genus"),
      (prov["accession"], prov["found_at_rank"]))
check("the refused record is logged with its reason",
      [(r["accession"], r["problems"]) for r in prov["refused_before_it"]]
      == [("BAD.1", ["ND1 1 internal stop(s) (code 5)"])], prov["refused_before_it"])
check("the GenBank is written as served", out.read_text() == DB["11"], len(out.read_text()))
check("provenance alongside", json.loads(out.with_suffix(".provenance.json").read_text())["accession"]
      == "GOOD.1", out.with_suffix(".provenance.json").name)
check("one fetch per node with results", fetched == [["10", "11"]], fetched)

check("no gene absent in a full record", prov["absent_genes"] == [], prov["absent_genes"])

# Shared absence. Nematode-like genus: two records, both without ATP8 and
# otherwise valid -> the first is taken at the genus, with the absence recorded.
DB.update({"20": gb_text("NEMA.1", drop="ATP8"), "21": gb_text("NEMB.1", drop="ATP8"),
           "30": gb_text("NOND2.1", drop="ND2"), "31": gb_text("STOPND2.1", bad="ND1"),
           "32": gb_text("FULL.1")})
fr.search = lambda t: {"1": [], "2": ["20", "21"], "3": ["20", "21", "11"]}[t]
prov = fr.fetch_reference("Genus species", out)
check("absence shared by the genus: first record taken there",
      (prov["accession"], prov["found_at_rank"], prov["absent_genes"], prov["records_inspected"])
      == ("NEMA.1", "genus", ["ATP8"], 2),
      (prov["accession"], prov["found_at_rank"], prov["absent_genes"], prov["records_inspected"]))
check("the accepted record is not listed as refused",
      [r["accession"] for r in prov["refused_before_it"]] == ["NEMB.1"], prov["refused_before_it"])

# A lone record without ND2 at the species is not enough; at the genus a
# relative annotates ND2 (with a stop elsewhere), so the absence is not shared;
# the family has a full record, which is taken.
fr.search = lambda t: {"1": ["30"], "2": ["30", "31"], "3": ["30", "31", "32"]}[t]
prov = fr.fetch_reference("Genus species", out)
check("unshared absence refused; full record at the family taken",
      (prov["accession"], prov["found_at_rank"], prov["absent_genes"])
      == ("FULL.1", "family", []), (prov["accession"], prov["found_at_rank"]))

# Records without any CDS do not witness an absence: one nematode-like record
# plus an unannotated contig at the genus is not enough; the second nematode-like
# record at the family is, and the first one (closer) is taken.
DB["40"] = gb_text("WGS.1", drop="ALL")
fr.search = lambda t: {"1": [], "2": ["20", "40"], "3": ["20", "40", "21"]}[t]
prov = fr.fetch_reference("Genus species", out)
check("unannotated record not counted as a witness",
      (prov["accession"], prov["found_at_rank"], prov["records_inspected"])
      == ("NEMA.1", "family", 2), (prov["accession"], prov["found_at_rank"], prov["records_inspected"]))

# At the same node, a full record wins over a shared absence.
fr.search = lambda t: {"1": [], "2": ["20", "21", "11"], "3": []}[t]
prov = fr.fetch_reference("Genus species", out)
check("full record preferred to shared absence at the same node",
      (prov["accession"], prov["absent_genes"]) == ("GOOD.1", []), prov["accession"])

print(f"\n{'TEST OK' if not failures else 'TEST FAILED'}")
sys.exit(len(failures) > 0)
