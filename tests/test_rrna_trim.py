#!/usr/bin/env python3
"""Standalone test for trim_rrna_ends_to_trnas in refinement.

In the stingless bee read-backbone, MitoFinder's rrnL runs 37 nt into trnL1, and
rrnS 2 nt into trnV. The tRNA boundary comes from structure; the rRNA one is
approximate. In an end overlap, the rRNA is pulled back to the tRNA — at both
ends, on both strands, with its `gene` feature. A tRNA lying entirely inside the
rRNA is not an end and stays as it is.
"""
import sys
import tempfile
from pathlib import Path

from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

sys.path.insert(0, str(Path(__file__).parent.parent))
from mitocurator.refinement import trim_rrna_ends_to_trnas


def main():
    rec = SeqRecord(Seq("A" * 5000), id="t")

    def add(a, b, ftype, name, strand=1, gene=False):
        q = {"product": [name]}
        if gene:
            rec.features.append(SeqFeature(FeatureLocation(a, b, strand=strand),
                                           type="gene", qualifiers=dict(q)))
        f = SeqFeature(FeatureLocation(a, b, strand=strand), type=ftype, qualifiers=q)
        rec.features.append(f)
        return f

    rrnL = add(1000, 2400, "rRNA", "rrnL", gene=True)   # 3' runs into trnL1
    add(2363, 2425, "tRNA", "tRNA-Leu")                  # 37 nt under rrnL
    trnV = add(2900, 2968, "tRNA", "tRNA-Val", strand=-1)
    rrnS = add(2966, 3720, "rRNA", "rrnS", strand=-1)    # 5' runs 2 nt into trnV
    rrnX = add(4000, 4800, "rRNA", "rrnX")               # nested tRNA: stays
    add(4300, 4365, "tRNA", "tRNA-Trp")

    rows = trim_rrna_ends_to_trnas(rec, Path(tempfile.mkdtemp()) / "t.tsv")
    gene_L = [f for f in rec.features if f.type == "gene"][0]

    failures = []
    def check(label, cond, got):
        print(f"{'OK  ' if cond else 'FAIL'} {label}: {got}")
        if not cond:
            failures.append(label)

    check("rrnL pulled back to the start of tRNA-Leu",
          (int(rrnL.location.start), int(rrnL.location.end)) == (1000, 2363), rrnL.location)
    check("the rrnL gene feature is pulled back with it", gene_L.location == rrnL.location, gene_L.location)
    check("rrnS pulled back to the end of tRNA-Val, on the − strand",
          (int(rrnS.location.start), int(rrnS.location.end), rrnS.location.strand) == (2968, 3720, -1),
          rrnS.location)
    check("a nested tRNA leaves the rRNA alone",
          (int(rrnX.location.start), int(rrnX.location.end)) == (4000, 4800), rrnX.location)
    check("the tRNA never changes", (int(trnV.location.start), int(trnV.location.end)) == (2900, 2968),
          trnV.location)
    check("two rows in the log, with the trimmed nt", [r[5] for r in rows] == [37, 2], rows)

    print(f"\n{'TEST OK' if not failures else 'TEST FAILED'}")
    sys.exit(len(failures) > 0)


if __name__ == "__main__":
    main()
