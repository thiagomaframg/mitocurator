#!/usr/bin/env python3
"""Standalone test for the `problem` field of the audit log.

`problem` used to be derived from the stop count alone —
`"PROBLEM_INTERNAL_STOP" if stops_bef > 0 else "MISSING"` — so it read "MISSING"
for every gene that translated cleanly, boundary shifts and truncations
included. Measured over three real runs (one amphibian, two fish): all 70 entries that got as far as
building a candidate carried `problem: "MISSING"` and `problem_reason:
"COORD_SHIFT"`. Not one of them was an absent gene.

The audit log is the record the curation argument rests on, so the label has to
name the trigger that actually sent the gene to local_consensus. One synthetic
molecule, three genes, one trigger each:

  1. COX1 — one spurious base inserted in the assembly: frameshift, internal
     stops, arrives from cds_refinement_candidates.tsv with
     problem_reason=INTERNAL_STOP. Criterion: problem == "INTERNAL_STOP".
  2. CYTB — clean frame, annotated 60 nt off its real extent, arrives with
     problem_reason=COORD_SHIFT. Criterion: problem == "COORD_SHIFT".
  3. ND4  — present in the molecule and in the reads, absent from the
     annotation: arrives from missing_gene_candidates.tsv, which has no
     problem_reason column at all. Criterion: problem == "GENE_ABSENT".

summary.tsv is written from the same label and is checked against the entries.
With the old code all three cases fail (PROBLEM_INTERNAL_STOP, MISSING,
MISSING).
"""
import random
import sys
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import FeatureLocation, SeqFeature

sys.path.insert(0, str(Path(__file__).parent.parent))
from mitocurator.local_consensus import repair_cds_local_consensus

CODE      = 5            # invertebrate: TAA and TAG are the stops (AGA/AGG are Ser)
STOPS     = {"TAA", "TAG"}
GENES     = {"COX1": 900, "CYTB": 750, "ND4": 690}
SPACER    = 300
READ_LEN  = 4000
COVERAGE  = 60
ERR_RATE  = 0.001
COORD_OFF = 60           # how far the CYTB annotation misses the boundary

EXPECTED = {"COX1": "INTERNAL_STOP", "CYTB": "COORD_SHIFT", "ND4": "GENE_ABSENT"}


def random_cds(n_nt: int, rng: random.Random) -> str:
    """In-frame CDS: ATG, codons without an internal stop, TAA at the end."""
    codons = ["ATG"]
    while len(codons) < n_nt // 3 - 1:
        c = "".join(rng.choice("ACGT") for _ in range(3))
        if c not in STOPS:
            codons.append(c)
    codons.append("TAA")
    return "".join(codons)


def build_molecule(rng):
    """True molecule, plus the coordinates of each gene (0-based)."""
    seq, coords = [], {}
    pos = 0
    seq.append("".join(rng.choice("AT") for _ in range(SPACER))); pos += SPACER
    for gene, n in GENES.items():
        cds = random_cds(n, rng)
        coords[gene] = (pos, pos + len(cds))
        seq.append(cds); pos += len(cds)
        seq.append("".join(rng.choice("AT") for _ in range(SPACER))); pos += SPACER
    return "".join(seq), coords


def frameshift(truth: str, coords: dict, gene: str) -> tuple[str, dict]:
    """Insert a spurious base in the middle of a gene and readjust the coordinates."""
    a, b = coords[gene]
    at = a + (b - a) // 2
    s = truth[:at] + "T" + truth[at:]
    novas = {}
    for g, (c, d) in coords.items():
        if c >= at:
            novas[g] = (c + 1, d + 1)
        elif d > at:
            novas[g] = (c, d + 1)
        else:
            novas[g] = (c, d)
    return s, novas


def write_reads(truth: str, path: Path, rng):
    n = int(COVERAGE * len(truth) / READ_LEN)
    with open(path, "w") as fh:
        for i in range(n):
            start = rng.randint(-READ_LEN + 500, len(truth) - 500)
            lo, hi = max(0, start), min(len(truth), start + READ_LEN)
            bases = list(truth[lo:hi])
            for j in range(len(bases)):
                if rng.random() < ERR_RATE:
                    bases[j] = rng.choice("ACGT")
            s = "".join(bases)
            fh.write(f"@read{i}\n{s}\n+\n{'I' * len(s)}\n")


def write_gb(path: Path, seq: str, coords: dict, name: str):
    rec = SeqRecord(Seq(seq), id=name, name=name, description=name,
                    annotations={"molecule_type": "DNA", "topology": "circular"})
    for gene, (a, b) in coords.items():
        rec.features.append(SeqFeature(FeatureLocation(a, b, strand=1), type="CDS",
                                       qualifiers={"gene": [gene]}))
    SeqIO.write(rec, str(path), "genbank")


def build_problems(assembly: str, coords: dict) -> list[dict]:
    """One problem per gene, each as the refinement step would write it."""
    a, b = coords["COX1"]
    aa = str(Seq(assembly[a:b]).translate(table=CODE))
    cox1_stops = aa.rstrip("*").count("*")
    assert cox1_stops > 0, "the COX1 frameshift should yield internal stops"

    c, d = coords["CYTB"]
    e, f = coords["ND4"]
    return [
        # cds_refinement_candidates.tsv, internal-stop branch
        {"gene": "COX1", "old_start": a + 1, "old_end": b, "old_strand": "+",
         "old_internal_stop_count": cox1_stops, "problem_reason": "INTERNAL_STOP"},
        # cds_refinement_candidates.tsv, discordant-boundary branch
        {"gene": "CYTB", "old_start": c + 1 + COORD_OFF, "old_end": d + COORD_OFF,
         "old_strand": "+", "old_internal_stop_count": 0,
         "problem_reason": "COORD_SHIFT"},
        # missing_gene_candidates.tsv: the TSV has no problem_reason column
        {"gene": "ND4", "start": e + 1, "end": f, "strand": "+",
         "internal_stop_count": 0},
    ]


def main():
    tmp = Path(sys.argv[1] if len(sys.argv) > 1 else "output_test/problem_label")
    tmp.mkdir(parents=True, exist_ok=True)
    rng = random.Random(23)

    truth, coords_truth = build_molecule(rng)
    ref_gb = tmp / "reference.gb"
    write_gb(ref_gb, truth, coords_truth, "ref")
    reads_fq = tmp / "reads.fastq"
    write_reads(truth, reads_fq, rng)

    assembly, coords = frameshift(truth, coords_truth, "COX1")

    # ND4 is left out of the annotation: it is the truly absent gene. CYTB comes in
    # with a shifted boundary, which is what refinement sees as COORD_SHIFT.
    annotated = {"COX1": coords["COX1"],
                "CYTB": (coords["CYTB"][0] + COORD_OFF, coords["CYTB"][1] + COORD_OFF)}
    asm_gb = tmp / "assembly.gb"
    write_gb(asm_gb, assembly, annotated, "synth")
    record, = SeqIO.parse(str(asm_gb), "genbank")

    config = {
        "project": {"name": "problem_label", "genetic_code": CODE},
        "input":   {"mitogenome": str(asm_gb), "reference_gb": str(ref_gb)},
        "output":  {"outdir": str(tmp)},
        "reads":   {"hifi": str(reads_fq), "technology": "hifi"},
        "local_consensus": {"apply_genes": "all", "apply_without_review": True,
                        "flank_bp": 200, "min_mq": 20, "min_depth": 5,
                            "maj_freq": 0.70, "threads": 8},
    }
    entries = repair_cds_local_consensus(config, record, build_problems(assembly, coords),
                                         tmp, mode="suggest")

    by_gene = {e["gene"]: e for e in entries if e["gene"] in GENES}

    failures = []
    for gene, expected in EXPECTED.items():
        e = by_gene.get(gene)
        if e is None:
            failures.append(f"{gene}: no entry in the audit log")
            print(f"FAIL {gene:5s} no entry")
            continue
        got = e.get("problem")
        reason  = e["evidence"].get("problem_reason", "—")
        ok = got == expected
        print(f"{'OK  ' if ok else 'FAIL'} {gene:5s} problem={got!s:20s} "
              f"problem_reason={reason!s:18s} action={e['action']}")
        if not ok:
            failures.append(f"{gene}: problem={got!r}, expected {expected!r} "
                          f"(action {e['action']})")

    # summary.tsv is written from the same label: it has to say the same.
    summary = tmp / "05_local_consensus" / "summary.tsv"
    if summary.exists():
        import pandas as pd
        df = pd.read_csv(summary, sep="\t")
        for _, row in df.iterrows():
            if row["gene"] in EXPECTED and row["problem"] != EXPECTED[row["gene"]]:
                failures.append(f"summary.tsv {row['gene']}: problem={row['problem']!r}, "
                              f"expected {EXPECTED[row['gene']]!r}")
        print(f"      summary.tsv: {len(df)} row(s), "
              f"problem = {sorted(set(df['problem']))}")
    elif any(e["action"] in ("SUGGEST", "APPLIED") for e in by_gene.values()):
        failures.append("summary.tsv was not written although there is a candidate")

    print(f"\n{'TEST OK' if not failures else 'TEST FAILED'}")
    for f in failures:
        print(f"  - {f}")
    sys.exit(len(failures))


if __name__ == "__main__":
    main()
