#!/usr/bin/env python3
"""Standalone test: the origin is not left inside a gene whose annotation is cut short.

A frameshift in COX1 leaves the annotation with the 3' part only; rotating to COX1
cuts the molecule there, so the 5' part sits at the other end of the linear
sequence. The splice replaced the annotated part with the whole gene and the 5'
part stayed, written twice (benchmark grid 2026-11-27: 9 of 779 runs, COX1).

The same with only 24 nt on the other side, which no tblastn hit shows: they were
left out of the repair and of the gene (seen in a stingless bee, COX1 7 codons short).

split_genes, clear_origin and find_gene_feature are checked directly, then two whole
`run`s in apply: the final molecule must be the truth, whatever its origin, and start
with the whole COX1.
"""
import random
import subprocess
import sys
import tempfile
from pathlib import Path

import yaml
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

REPO = Path(__file__).parent.parent
sys.path.insert(0, str(REPO))
from mitocurator.rotate import clear_origin, find_gene_feature, split_genes

STOPS     = {"TAA", "TAG"}
GENE_NT   = 900
SPACER    = 500
READ_LEN  = 1500
COVER     = 60
ERR_RATE  = 0.001
# The base COX1 loses in the assembly: far from its start, and 24 nt into it.
LOST_AT   = {"far": 300, "near": 22}

failures = []


def check(label, got, want):
    print(f"{'OK  ' if got == want else 'FAIL'} {label}: {got} (want {want})")
    if got != want:
        failures.append(label)


def check_split_genes():
    n, pad, size = 10000, 60, {"G": 300}
    # + strand: residues 101-300 at the start, 1-100 at the end of the molecule.
    far = (1, 100, 9701, 10000, 150.0)
    near = (101, 300, 1, 600, 400.0)
    check("+ strand, rest at the other end",
          split_genes({"G": [near, far]}, size, n, pad), {"G": (-300, 600)})
    check("no hit at the other end",
          split_genes({"G": [near]}, size, n, pad), {})
    check("other hit on the other strand",
          split_genes({"G": [near, (1, 100, 10000, 9701, 150.0)]}, size, n, pad), {})
    check("other hit with the residues already there",
          split_genes({"G": [near, (101, 200, 9701, 10000, 150.0)]}, size, n, pad), {})
    check("overflow within the pad needs no second hit",
          split_genes({"G": [(11, 300, 1, 870, 400.0)]}, size, n, pad), {"G": (-30, 870)})
    check("overflow within the pad, − strand",
          split_genes({"G": [(1, 290, 870, 1, 400.0)]}, size, n, pad), {"G": (-30, 870)})
    check("gene that ends at the origin",
          split_genes({"G": [(1, 300, 1, 900, 400.0)]}, size, n, pad), {})
    # − strand: the residues past the left end are the C-terminal ones.
    check("− strand, rest at the other end",
          split_genes({"G": [(1, 200, 600, 1, 400.0), (201, 300, 10000, 9701, 150.0)]},
                      size, n, pad), {"G": (-300, 600)})
    check("past the right end",
          split_genes({"G": [(1, 200, 9401, 10000, 400.0), (201, 300, 1, 300, 150.0)]},
                      size, n, pad), {"G": (9400, 10300)})


def check_find_gene_feature():
    # The splice widens the CDS; the gene feature keeps the annotator's extent until
    # the final step.
    rec = SeqRecord(Seq("A" * 1000), features=[
        SeqFeature(FeatureLocation(a, b, strand=1), type=t, qualifiers={"gene": [g]})
        for t, g, a, b in (("gene", "COX1", 124, 400), ("CDS", "COX1", 100, 400),
                           ("gene", "ND1", 500, 800))])
    check("the CDS before its gene feature",
          int(find_gene_feature(rec, "COX1").location.start), 100)
    check("a gene feature alone", int(find_gene_feature(rec, "ND1").location.start), 500)


def check_clear_origin():
    check("longest gap", clear_origin([(0, 100), (200, 300), (900, 950)], 1000), 600)
    check("gap across the origin", clear_origin([(100, 800)], 1000), 950)
    check("interval past an end", clear_origin([(-100, 100), (200, 850)], 1000), 150)
    check("no gap", clear_origin([(0, 1000)], 1000), None)


def random_cds(n_nt: int, rng: random.Random) -> str:
    codons = ["ATG"]
    while len(codons) < n_nt // 3 - 1:
        c = "".join(rng.choice("ACGT") for _ in range(3))
        if c not in STOPS:
            codons.append(c)
    return "".join(codons + ["TAA"])


def write_gb(path: Path, seq: str, coords: dict, name: str):
    rec = SeqRecord(Seq(seq), id=name, name=name, description=name,
                    annotations={"molecule_type": "DNA", "topology": "circular"})
    for gene, (a, b) in coords.items():
        for kind in ("gene", "CDS"):
            rec.features.append(SeqFeature(FeatureLocation(a, b, strand=1), type=kind,
                                           qualifiers={"gene": [gene]}))
    SeqIO.write(rec, str(path), "genbank")


def write_reads(source: str, path: Path, rng):
    circle = source + source
    with open(path, "w") as fh:
        for i in range(int(COVER * len(source) / READ_LEN)):
            start = rng.randrange(len(source))
            bases = list(circle[start:start + READ_LEN])
            for j in range(len(bases)):
                if rng.random() < ERR_RATE:
                    bases[j] = rng.choice("ACGT")
            s = "".join(bases)
            fh.write(f"@r{i}\n{s}\n+\n{'I' * len(s)}\n")


def check_run(tmp: Path, case: str):
    lost_at = LOST_AT[case]
    rng = random.Random(17)
    spacer = lambda: "".join(rng.choice("ACGT") for _ in range(SPACER))
    cox1, cytb = random_cds(GENE_NT, rng), random_cds(GENE_NT, rng)
    head, mid, tail = spacer(), spacer(), spacer()
    truth = head + cox1 + mid + cytb + tail
    c0, b0 = len(head), len(head) + GENE_NT + len(mid)
    write_gb(tmp / "reference.gb", truth,
             {"COX1": (c0, c0 + GENE_NT), "CYTB": (b0, b0 + GENE_NT)}, "ref")
    write_reads(truth, tmp / "reads.fastq", rng)

    asm = truth[:c0 + lost_at] + truth[c0 + lost_at + 1:]
    write_gb(tmp / "assembly.gb", asm,
             {"COX1": (c0 + lost_at + 2, c0 + GENE_NT - 1),
              "CYTB": (b0 - 1, b0 + GENE_NT - 1)}, "synth")

    config = {
        "project": {"name": "synth", "topology": "circular", "genetic_code": 5,
                    "gb_division": "INV", "rotate_to": "COX1"},
        "input": {"mitogenome": str(tmp / "assembly.gb"),
                  "reference_gb": str(tmp / "reference.gb")},
        "output": {"outdir": str(tmp / "out")},
        "reads": {"technology": "hifi", "hifi": str(tmp / "reads.fastq")},
        "mitfi": {"enabled": False},
        "local_consensus": {"apply_genes": "all", "apply_without_review": True,
                        "enabled": True, "mode": "apply", "threads": 4},
        "final_molecule": {"enabled": True},
    }
    (tmp / "config.yaml").write_text(yaml.safe_dump(config))
    run = subprocess.run(
        [sys.executable, "-m", "mitocurator.cli", "run", "--config",
         str(tmp / "config.yaml")], cwd=tmp, env={**__import__("os").environ,
         "PYTHONPATH": str(REPO)}, capture_output=True, text=True)
    if run.returncode:
        print(run.stdout[-3000:], run.stderr[-3000:])
        failures.append("run failed")
        return
    final = SeqIO.read(tmp / "out/07_final_molecule/final_molecule.gb", "genbank")
    mol = str(final.seq).upper()
    check(f"{case}: final length", len(mol), len(truth))
    check(f"{case}: final molecule is the truth",
          len(mol) == len(truth) and mol in truth + truth, True)
    check(f"{case}: whole COX1 at the start",
          [str(f.location) for f in final.features
           if f.type == "CDS" and f.qualifiers["gene"] == ["COX1"]], [f"[0:{GENE_NT}](+)"])
    check(f"{case}: origin moved",
          (tmp / "out/02_rotation/before_refinement/origin_moved.tsv").exists(), True)


def main():
    check_split_genes()
    check_clear_origin()
    check_find_gene_feature()
    out = REPO / "output_test"
    out.mkdir(exist_ok=True)
    for case in LOST_AT:
        with tempfile.TemporaryDirectory(dir=out) as tmp:
            check_run(Path(tmp), case)
    print(f"\n{'TEST OK' if not failures else 'TEST FAILED'}")
    for x in failures:
        print(f"  - {x}")
    sys.exit(len(failures) > 0)


if __name__ == "__main__":
    main()
