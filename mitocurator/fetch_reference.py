"""Download the complete mitogenome of the closest species, for input.reference_gb.

Given a scientific name or an NCBI TaxID, the lineage is climbed from the taxon
itself towards the root, and at each node NCBI nucleotide is searched for
complete mitochondrial genomes inside it (RefSeq first). The first record whose
13 protein-coding genes are all present, none partial (< or >) and none with an
internal stop under the record's own transl_table is the reference. Nothing
closer than the node it was found at had one that passed.

A gene can be missing from a whole lineage — nematodes have no ATP8, and
neither do some bivalves and flatworms — so requiring all 13 sends those taxa to
a reference outside their phylum (Caenorhabditis elegans ended on a termite).
An absence is therefore accepted when it is shared: when no record inspected so
far, at least two that annotate some PCG, annotates that gene at all. Every record inspected lies
inside the current node, so the absence is a property of the clade, not of one
annotation; a single record that forgot ND2 is still refused, and so is any
absence contradicted by a relative that has the gene, even partial or with a
stop. Partial genes and internal stops are never accepted. A record with all 13
at the node is still preferred to one with a shared absence.

Taxonomic proximity does not make an annotation correct — GenBank mitogenomes
carry annotation errors, which is why every candidate is checked before it is
taken, and why each one refused is recorded with the reason. Choosing by
sequence similarity to the sample was ruled out on purpose: the acceptance gates
measure the annotation and the candidate against the reference, and a reference
picked for resembling the annotation would bias that comparison.

The GenBank text is written exactly as NCBI served it, and a provenance JSON
next to it records the query, the node, the accession.version and the date, so
the run that uses it can be reproduced without network access.
"""
from __future__ import annotations

import io
import json
import os
import time
from datetime import datetime
from pathlib import Path

from Bio import Entrez, SeqIO
from Bio.Seq import Seq

from .refinement import EXPECTED_GENE_SET, _normalize_token
from .utils import PARTIAL_STOPS, coding_nt

_PCGS = set(EXPECTED_GENE_SET["CDS"])
_MAX_CANDIDATES = 10
_QUERY = ('txid{taxid}[Organism:exp] AND mitochondrion[filter] '
          'AND "complete genome"[Title] NOT UNVERIFIED[Title]')
# Without an API key NCBI allows 3 requests per second, with one 10.
_PAUSE = 0.34


def _call(fn, parse=True, **kw):
    handle = fn(**kw)
    try:
        return Entrez.read(handle) if parse else handle.read()
    finally:
        handle.close()
        time.sleep(_PAUSE)


def resolve_taxid(taxon: str) -> str:
    """A TaxID as given, or the single TaxID of a scientific name."""
    if taxon.strip().isdigit():
        return taxon.strip()
    ids = _call(Entrez.esearch, db="taxonomy", term=f'"{taxon}"[Scientific Name]')["IdList"]
    if len(ids) != 1:
        raise RuntimeError(f"'{taxon}' resolves to {len(ids)} TaxIDs in NCBI Taxonomy "
                           f"({', '.join(ids) or 'none'}); pass the TaxID instead")
    return ids[0]


def lineage(taxid: str) -> list[tuple[str, str, str]]:
    """(taxid, name, rank) from the taxon itself up to the root."""
    t = _call(Entrez.efetch, db="taxonomy", id=taxid)[0]
    up = [(x["TaxId"], x["ScientificName"], x["Rank"]) for x in t.get("LineageEx", [])]
    return [(t["TaxId"], t["ScientificName"], t["Rank"])] + up[::-1]


def search(taxid: str) -> list[str]:
    """Up to _MAX_CANDIDATES complete mitogenome UIDs under a node, RefSeq first."""
    term = _QUERY.format(taxid=taxid)
    ref = _call(Entrez.esearch, db="nuccore", term=term + " AND refseq[filter]",
                retmax=_MAX_CANDIDATES)["IdList"]
    rest = _call(Entrez.esearch, db="nuccore", term=term, retmax=_MAX_CANDIDATES)["IdList"]
    return list(dict.fromkeys(ref + rest))[:_MAX_CANDIDATES]


def fetch_genbank(uids: list[str]) -> list[str]:
    """GenBank flat text of each UID, one string per record."""
    text = _call(Entrez.efetch, parse=False, db="nuccore", id=",".join(uids),
                 rettype="gb", retmode="text")
    return [r.strip() + "\n//\n" for r in text.split("\n//") if r.strip()]


def cds_check(rec, fallback_code: int | None) -> list[str]:
    """Why the record cannot serve as reference; empty when all 13 PCGs pass.

    An absent gene is reported as "<GENE> absent"; whether that absence is
    acceptable is decided by fetch_reference, from the other records.
    """
    seen, problems = set(), []
    for f in rec.features:
        if f.type != "CDS":
            continue
        raw = (f.qualifiers.get("gene") or f.qualifiers.get("product") or [""])[0]
        gene = _normalize_token(raw).upper()
        if gene not in _PCGS:
            continue
        loc = str(f.location)
        if "<" in loc or ">" in loc:
            problems.append(f"{gene} partial")
            continue
        code = f.qualifiers.get("transl_table", [fallback_code])[0]
        if code is None:
            problems.append(f"{gene} has no transl_table")
            continue
        nt = coding_nt(f, rec.seq)
        tail = nt[len(nt) - len(nt) % 3:]
        aa = str(Seq(nt[:len(nt) - len(tail)]).translate(table=int(code)))
        # One stop ends a CDS; a second one before it is inside the annotated span.
        aa = aa[:-1] if aa.endswith("*") and not tail else aa
        # A length that is not a multiple of three is only the truncated stop T/TA.
        if tail and tail not in PARTIAL_STOPS:
            problems.append(f"{gene} length not a multiple of three")
            continue
        if "*" in aa:
            problems.append(f"{gene} {aa.count('*')} internal stop(s) (code {code})")
            continue
        seen.add(gene)
    missing = sorted(_PCGS - seen - {p.split()[0] for p in problems})
    return problems + [f"{g} absent" for g in missing]


def fetch_reference(taxon: str, out: Path, email: str | None = None,
                    api_key: str | None = None, genetic_code: int | None = None) -> dict:
    global _PAUSE
    Entrez.tool = "mitocurator"
    Entrez.email = email
    Entrez.api_key = api_key or os.environ.get("NCBI_API_KEY")
    if Entrez.api_key:
        _PAUSE = 0.11

    taxid = resolve_taxid(taxon)
    nodes = lineage(taxid)
    tried, refused = set(), []
    # Records whose only problem is absent genes, nearest first, and the genes
    # that no record inspected so far annotates (None before the first record).
    absence_only, shared_absent, n_seen = [], None, 0
    for node_id, node_name, rank in nodes:
        uids = [u for u in search(node_id) if u not in tried]
        tried.update(uids)
        if not uids:
            continue
        for text in fetch_genbank(uids):
            rec = SeqIO.read(io.StringIO(text), "genbank")
            problems = cds_check(rec, genetic_code)
            absent = {p.split()[0] for p in problems if p.endswith(" absent")}
            # A record that annotates no PCG at all (a WGS contig deposited
            # without features: three of the four C. elegans records) is no
            # witness to any absence.
            if absent != _PCGS:
                n_seen += 1
                shared_absent = absent if shared_absent is None else shared_absent & absent
            if not problems:
                return _write(text, rec, out, taxon, taxid, nodes, node_id, node_name,
                              rank, refused, [], n_seen)
            refused.append({"accession": rec.id, "organism": rec.annotations.get("organism"),
                            "node": node_name, "rank": rank, "problems": problems})
            if len(absent) == len(problems):
                absence_only.append((text, rec, absent))
        for text, rec, absent in absence_only:
            if n_seen >= 2 and absent == shared_absent:
                refused = [r for r in refused if r["accession"] != rec.id]
                return _write(text, rec, out, taxon, taxid, nodes, node_id, node_name,
                              rank, refused, sorted(absent), n_seen)
    raise RuntimeError(f"no complete mitogenome with valid CDS under any node of the "
                       f"lineage of {nodes[0][1]} ({len(refused)} refused)")


def _write(text, rec, out, taxon, taxid, nodes, node_id, node_name, rank, refused,
           absent, n_seen) -> dict:
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(text, encoding="utf-8")
    prov = {
        "query_taxon": taxon, "query_taxid": taxid, "query_name": nodes[0][1],
        "found_at_node": node_name, "found_at_taxid": node_id, "found_at_rank": rank,
        "accession": rec.id, "organism": rec.annotations.get("organism"),
        "definition": rec.description, "length_bp": len(rec.seq),
        "refseq": rec.id.startswith("NC_"),
        "search_term": _QUERY.format(taxid=node_id),
        # Genes absent from this record and from every other record inspected
        # (records_inspected of them, all inside found_at_node).
        "absent_genes": absent,
        "records_inspected": n_seen,
        "refused_before_it": refused,
        "downloaded": datetime.now().isoformat(timespec="seconds"),
        "gb_path": str(out),
    }
    out.with_suffix(".provenance.json").write_text(
        json.dumps(prov, indent=1, ensure_ascii=False), encoding="utf-8")
    return prov
