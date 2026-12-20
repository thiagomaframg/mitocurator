#!/usr/bin/env python3
"""Standalone test: splices land on the record, not on input coordinates.

The loop goes through the genes by the start of their annotation, but step [0]
anchors each one wherever the reference protein hits. When a gene annotated
downstream is anchored upstream of the next one and its splice changes the
length, the coordinates of that next gene, measured on the input molecule, no
longer hold in the record: the splice lands shifted, leaves a copy of one end of
the gene and deletes as much at the other, with excised and inserted sizes
unchanged. Stingless bee: ND4 (annotated at 17004, anchored at 4966, -35 nt)
shifted CYTB, ND6 and ND4L.

Synthetic case, assembly = truth except:
  MOVED  — INSERT_NT of junk in the middle of the gene, and its annotation on the
           spacer at the end of the molecule, so it is processed first and spliced
           upstream of SECOND.
  SECOND — between MOVED's locus and its annotation, one internal stop.
Expected: the repaired molecule equals the truth.

_lift is also checked directly, on a boundary inside a replaced stretch.

Overlapping genes (G. jameensis ND6/CYTB, benchmark grid 2026-11-27): UP ends
8 nt into DOWN, and the assembly lacks one A of DOWN right after UP's end. DOWN is
repaired first and gets the A back; the splice of UP must not take it away.
"""
import random
import sys
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

sys.path.insert(0, str(Path(__file__).parent.parent))
from mitocurator.local_consensus import _lift, repair_cds_local_consensus

CODE      = 5
STOPS     = {"TAA", "TAG"}
GENE_NT   = 750
INSERT_NT = 36
SPACER    = 400
READ_LEN  = 1200
COVER     = 70
ERR_RATE  = 0.001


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
        rec.features.append(SeqFeature(FeatureLocation(a, b, strand=1), type="CDS",
                                       qualifiers={"gene": [gene]}))
    SeqIO.write(rec, str(path), "genbank")


def write_reads(source: str, path: Path, rng):
    with open(path, "w") as fh:
        for i in range(int(COVER * len(source) / READ_LEN)):
            start = rng.randint(-READ_LEN + 300, len(source) - 300)
            bases = list(source[max(0, start):min(len(source), start + READ_LEN)])
            for j in range(len(bases)):
                if rng.random() < ERR_RATE:
                    bases[j] = rng.choice("ACGT")
            s = "".join(bases)
            fh.write(f"@r{i}\n{s}\n+\n{'I' * len(s)}\n")


def check_lift(failures: list):
    rng = random.Random(3)
    old = "".join(rng.choice("ACGT") for _ in range(150))
    # 3 nt gained 100 nt into the replaced stretch [1000, 1150).
    splices = [(1000, old, old[:100] + "TAA" + old[100:])]
    for label, pos, want in (("before the splice", 900, 900),
                             ("at its start", 1000, 1000),
                             ("inside, before the insertion", 1010, 1010),
                             ("inside, after the insertion", 1140, 1143),
                             ("at its end", 1150, 1153),
                             ("after it", 2000, 2003)):
        got = _lift(pos, splices)
        print(f"{'OK  ' if got == want else 'FAIL'} _lift {label}: {pos} -> {got} (want {want})")
        if got != want:
            failures.append(f"_lift {label}: {got}, expected {want}")


def check_overlap(tmp: Path, failures: list):
    rng = random.Random(31)
    spacer = lambda: "".join(rng.choice("AT") for _ in range(SPACER))
    # The last 8 nt of UP, ATGCTTAA, are the first 8 of DOWN, which goes on with an A.
    up = random_cds(GENE_NT, rng)[:-3] + "TATGCTTAA"
    down = "ATGCTTAAACCT" + random_cds(GENE_NT, rng)[12:]
    head = spacer()
    truth = head + up + down[8:] + spacer()
    u0, d0 = len(head), len(head) + len(up) - 8
    coords = {"UP": (u0, u0 + len(up)), "DOWN": (d0, d0 + len(down))}
    assert truth[u0:u0 + len(up)] == up and truth[d0:d0 + len(down)] == down

    ref_gb = tmp / "reference.gb"
    write_gb(ref_gb, truth, coords, "ref")
    reads_fq = tmp / "reads.fastq"
    write_reads(truth, reads_fq, rng)

    # UP gets a stop by one substitution, DOWN loses the last A of AAA.
    mid, new = next((p, truth[p:p + i] + b + truth[p + i + 1:p + 3])
                    for p in range(u0 + 360, u0 + GENE_NT - 30, 3)
                    for i in range(3) for b in "ACGT"
                    if truth[p:p + i] + b + truth[p + i + 1:p + 3] in STOPS)
    asm = truth[:mid] + new + truth[mid + 3:d0 + 8] + truth[d0 + 9:]
    asm_coords = {"UP": (u0, u0 + len(up)), "DOWN": (d0, d0 + len(down) - 1)}
    asm_gb = tmp / "assembly.gb"
    write_gb(asm_gb, asm, asm_coords, "synth")
    record, = SeqIO.parse(str(asm_gb), "genbank")

    problems = [{"gene": g, "start": a + 1, "end": b, "strand": "+",
                 "internal_stop_count": 1, "problem_reason": "COORD_SHIFT"}
                for g, (a, b) in asm_coords.items()]
    config = {
        "project": {"name": "splice_overlap", "genetic_code": CODE},
        "input":   {"mitogenome": str(asm_gb), "reference_gb": str(ref_gb)},
        "output":  {"outdir": str(tmp)},
        "reads":   {"hifi": str(reads_fq), "technology": "hifi"},
        "local_consensus": {"apply_genes": "all", "apply_without_review": True,
                        "flank_bp": 200, "min_mq": 20, "min_depth": 5,
                            "maj_freq": 0.70, "threads": 8},
    }
    entries = repair_cds_local_consensus(config, record, problems, tmp, mode="apply")

    actions = {e["gene"]: e["action"] for e in entries if e["gene"] in coords}
    for gene, (a, b) in coords.items():
        found = [str(f.extract(record.seq)) for f in record.features
                 if f.type == "CDS" and f.qualifiers["gene"][0] == gene]
        ok = actions.get(gene) == "APPLIED" and found == [truth[a:b]]
        print(f"{'OK  ' if ok else 'FAIL'} overlap, {gene}: {actions.get(gene)}, "
              f"CDS equals the truth")
        if not ok:
            failures.append(f"overlap {gene}: {actions.get(gene)} or CDS differs")
    ok = str(record.seq) == truth
    print(f"{'OK  ' if ok else 'FAIL'} overlap, molecule equals the truth "
          f"({len(record.seq)} nt, truth {len(truth)})")
    if not ok:
        failures.append("overlap: the repaired molecule differs from the truth")


def main():
    tmp = Path(sys.argv[1] if len(sys.argv) > 1 else "output_test/splice_record_coords")
    tmp.mkdir(parents=True, exist_ok=True)
    rng = random.Random(23)
    failures: list = []
    check_lift(failures)

    spacer = lambda: "".join(rng.choice("AT") for _ in range(SPACER))
    moved, second = random_cds(GENE_NT, rng), random_cds(GENE_NT, rng)
    parts = [spacer(), moved, spacer(), second, spacer(), spacer()]
    truth = "".join(parts)
    m0 = SPACER
    s0 = m0 + GENE_NT + SPACER
    coords = {"MOVED": (m0, m0 + GENE_NT), "SECOND": (s0, s0 + GENE_NT)}

    ref_gb = tmp / "reference.gb"
    write_gb(ref_gb, truth, coords, "ref")
    reads_fq = tmp / "reads.fastq"
    write_reads(truth, reads_fq, rng)

    # SECOND gets a stop by one substitution, MOVED the insertion in its middle.
    # first codon from the 120th on that one substitution turns into a stop
    mid, new = next((p, truth[p:p + i] + b + truth[p + i + 1:p + 3])
                    for p in range(s0 + 360, s0 + GENE_NT - 30, 3)
                    for i in range(3) for b in "ACGT"
                    if truth[p:p + i] + b + truth[p + i + 1:p + 3] in STOPS)
    junk = "".join(rng.choice("ACGT") for _ in range(INSERT_NT))
    cut = m0 + GENE_NT // 2
    asm = truth[:cut] + junk + truth[cut:mid] + new + truth[mid + 3:]
    ghost = len(asm) - SPACER + 50
    asm_coords = {"MOVED": (ghost, ghost + 300),
                  "SECOND": (s0 + INSERT_NT, s0 + INSERT_NT + GENE_NT)}
    asm_gb = tmp / "assembly.gb"
    write_gb(asm_gb, asm, asm_coords, "synth")
    record, = SeqIO.parse(str(asm_gb), "genbank")

    problems = [{"gene": g, "start": a + 1, "end": b, "strand": "+",
                 "internal_stop_count": 1 if g == "SECOND" else 0,
                 "problem_reason": "COORD_SHIFT"}
                for g, (a, b) in asm_coords.items()]
    config = {
        "project": {"name": "splice_record_coords", "genetic_code": CODE},
        "input":   {"mitogenome": str(asm_gb), "reference_gb": str(ref_gb)},
        "output":  {"outdir": str(tmp)},
        "reads":   {"hifi": str(reads_fq), "technology": "hifi"},
        "local_consensus": {"apply_genes": "all", "apply_without_review": True,
                        "flank_bp": 200, "min_mq": 20, "min_depth": 5,
                            "maj_freq": 0.70, "threads": 8},
    }
    entries = repair_cds_local_consensus(config, record, problems, tmp, mode="apply")

    actions = {e["gene"]: e["action"] for e in entries if e["gene"] in coords}
    for gene in coords:
        if actions.get(gene) != "APPLIED":
            failures.append(f"{gene}: action {actions.get(gene)}, expected APPLIED")

    written = {f.qualifiers["gene"][0]: str(f.extract(record.seq))
               for f in record.features if f.type == "CDS"}
    for gene, (a, b) in coords.items():
        ok = written.get(gene) == truth[a:b]
        print(f"{'OK  ' if ok else 'FAIL'} {gene}: CDS equals the truth")
        if not ok:
            failures.append(f"{gene}: CDS differs from the truth")
    ok = str(record.seq) == truth
    print(f"{'OK  ' if ok else 'FAIL'} molecule equals the truth "
          f"({len(record.seq)} nt, truth {len(truth)})")
    if not ok:
        failures.append("the repaired molecule differs from the truth")

    (tmp / "overlap").mkdir(exist_ok=True)
    check_overlap(tmp / "overlap", failures)

    print(f"\n{'TEST OK' if not failures else 'TEST FAILED'}")
    for f in failures:
        print(f"  - {f}")
    sys.exit(len(failures))


if __name__ == "__main__":
    main()
