#!/usr/bin/env python3
"""Standalone test: /translation and the gene feature follow the CDS in final_molecule.gb.

After apply, final_molecule.gb kept the old annotation's /translation in every
repaired CDS (ND2 of a fish sample with 322 aa on a CDS that translates to 348) and the gene
feature at the old coordinates (COX2: gene 1714..2418, CDS 1714..2404).

Criterion: for every CDS, the qualifier equals the translation of the final
sequence, computed here independently with Seq.translate(cds=True); and the gene
feature has the same coordinates as the CDS. Covers the CDS repaired by the splice,
the neighbour it shifts, a − strand CDS and a truncated stop (TA) with /transl_except.
"""
import sys
import tempfile
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

sys.path.insert(0, str(Path(__file__).parent.parent))
from mitocurator.final_molecule_preparation import run_final_molecule_preparation
from mitocurator.local_consensus import _apply_to_record

TT = 2  # vertebrate: ATT/ATA are start codons, AGA/AGG are stops

SPACER = "CCCCCCCCCC"
ND2_OLD = "ATT" + "GCT" * 20 + "TAA"             # 66 nt, 21 aa
ND2_NEW = "ATT" + "GCT" * 20 + "GGC" * 6 + "TAA"  # 84 nt, 27 aa (apply lengthens it)
ND4L = "ATG" + "CTG" * 15 + "TAG"                 # downstream neighbour, shifted
ND6_CODING = "ATA" + "TTC" * 12 + "AGG"           # − strand: goes into the record as RC
COX2_TRUNC = "ATG" + "AAA" * 10 + "TA"            # stop TA, completado por poli-A


def feature_pair(gene, start0, end0, strand, stale_translation, **extra):
    loc = FeatureLocation(start0, end0, strand=strand)
    cds_q = {"gene": [gene], "translation": [stale_translation], **extra}
    return [SeqFeature(loc, type="gene", qualifiers={"gene": [gene]}),
            SeqFeature(loc, type="CDS", qualifiers=cds_q)]


def build_record():
    parts, feats, pos = [], [], 0
    for gene, nt, strand, extra in (
        ("ND2", ND2_OLD, 1, {}),
        ("ND4L", ND4L, 1, {}),
        ("ND6", str(Seq(ND6_CODING).reverse_complement()), -1, {}),
        ("COX2", COX2_TRUNC, 1, {}),
    ):
        parts += [SPACER, nt]
        pos += len(SPACER)
        if gene == "COX2":
            extra = {"transl_except": [f"(pos:{pos + len(nt) - 1}..{pos + len(nt)},aa:TERM)"]}
        # old /translation, in the format MitoFinder leaves: with '*' at the end.
        feats += feature_pair(gene, pos, pos + len(nt), strand, "MAAA*", **extra)
        pos += len(nt)
    parts.append(SPACER)
    return SeqRecord(Seq("".join(parts)), id="test", annotations={"molecule_type": "DNA"},
                     features=feats)


def expected_translation(feat, seq):
    nt = feat.extract(seq)
    if "transl_except" in feat.qualifiers:  # incomplete stop: left out of the translation
        nt = nt[: len(nt) // 3 * 3] + "TAA"
    return str(nt.translate(table=TT, cds=True))


def main():
    rec = build_record()
    nd2 = next(f for f in rec.features if f.type == "CDS" and f.qualifiers["gene"] == ["ND2"])
    _apply_to_record(rec, "ND2", int(nd2.location.start), int(nd2.location.end), 1,
                     ND2_NEW, True, TT)

    failures = []
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        SeqIO.write(rec, str(tmp / "in.gb"), "genbank")
        config = {"project": {"genetic_code": TT, "gb_division": "VRT", "organism": "Teste"}}
        gb = run_final_molecule_preparation(config, tmp / "in.gb", tmp / "out")
        final = SeqIO.read(str(gb), "genbank")

    genes = {f.qualifiers["gene"][0]: f for f in final.features if f.type == "gene"}
    for f in final.features:
        if f.type != "CDS":
            continue
        g = f.qualifiers["gene"][0]
        got = f.qualifiers["translation"][0]
        exp = expected_translation(f, final.seq)
        print(f"{g:5s} {str(f.location):18s} {len(exp):3d} aa  {got}")
        if got != exp:
            failures.append(f"{g}: /translation {got!r}, real translation {exp!r}")
        if str(genes[g].location) != str(f.location):
            failures.append(f"{g}: gene {genes[g].location} vs CDS {f.location}")

    nd2_len = len(next(f for f in final.features
                       if f.type == "CDS" and f.qualifiers["gene"] == ["ND2"]).location)
    if nd2_len != len(ND2_NEW):
        failures.append(f"ND2: CDS with {nd2_len} nt, expected {len(ND2_NEW)} (splice not applied)")

    if failures:
        print("FAILED:")
        for x in failures:
            print(" ", x)
        sys.exit(1)
    print("TEST OK: /translation and gene follow the CDS in every feature")


if __name__ == "__main__":
    main()
