#!/usr/bin/env python3
"""Standalone test for the scaffold diagnostic in local_consensus.

`SCAFFOLD_MISMATCH` compares each candidate with the stretch of assembly it
replaces and flags, at diagnose level, an assembly that is not the molecule the
reads came from. The signal only means something if it stays quiet on a correct
scaffold, and that negative case had no end-to-end coverage: the other synthetic
tests call helpers directly and never reach repair_cds_local_consensus().

Both cases share the same reads, simulated from one true molecule:

  1. correct scaffold — assembly is the true molecule with one spurious base
     inserted in each gene (frameshift, internal stops). Candidates come back to
     the truth, so they differ from the excised span by that one base and the
     median identity sits near 100%. Criterion: no SCAFFOLD_MISMATCH entry.
  2. wrong scaffold   — same spurious bases, but on an assembly carrying 8% of
     substitutions, the order of divergence measured between the mitochondrial
     and the NUMT populations of stingless bee. Criterion: one SCAFFOLD_MISMATCH
     entry, DIAGNOSE_ONLY, and every gene still repaired to 0 internal stops —
     the diagnostic reports and decides nothing.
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
GENES     = {"COX1": 900, "CYTB": 750, "ND4": 690, "ATP6": 600}
SPACER    = 300
READ_LEN  = 4000
COVERAGE  = 60
ERR_RATE  = 0.001
DIVERGE   = 0.08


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
    pad = "".join(rng.choice("AT") for _ in range(SPACER))
    seq.append(pad); pos += SPACER
    for gene, n in GENES.items():
        cds = random_cds(n, rng)
        coords[gene] = (pos, pos + len(cds))
        seq.append(cds); pos += len(cds)
        pad = "".join(rng.choice("AT") for _ in range(SPACER))
        seq.append(pad); pos += SPACER
    return "".join(seq), coords


def frameshift(truth: str, coords: dict, rng) -> tuple[str, dict]:
    """Insert a spurious base in the middle of each gene (back to front)."""
    s = truth
    novas = dict(coords)
    for gene in sorted(coords, key=lambda g: -coords[g][0]):
        a, b = coords[gene]
        at = a + (b - a) // 2
        s = s[:at] + "T" + s[at:]
        for g2, (c, d) in novas.items():
            if c >= at:
                novas[g2] = (c + 1, d + 1)
            elif d > at:
                novas[g2] = (c, d + 1)
    return s, novas


def diverge(s: str, rng) -> str:
    out = list(s)
    for i in range(len(out)):
        if rng.random() < DIVERGE:
            out[i] = rng.choice([b for b in "ACGT" if b != out[i]])
    return "".join(out)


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


def run_case(tmp: Path, label: str, assembly: str, coords: dict,
             reads_fq: Path, ref_gb: Path) -> tuple[list[dict], object]:
    d = tmp / label
    d.mkdir(parents=True, exist_ok=True)
    asm_gb = d / "assembly.gb"
    write_gb(asm_gb, assembly, coords, "synth")
    record, = SeqIO.parse(str(asm_gb), "genbank")

    problems = []
    for gene, (a, b) in coords.items():
        aa = str(Seq(assembly[a:b]).translate(table=CODE))
        problems.append({
            "gene": gene, "start": a + 1, "end": b, "strand": "+",
            "internal_stop_count": aa.rstrip("*").count("*"),
            "problem_reason": "INTERNAL_STOP",
        })

    config = {
        "project": {"name": label, "genetic_code": CODE},
        "input":   {"mitogenome": str(asm_gb), "reference_gb": str(ref_gb)},
        "output":  {"outdir": str(d)},
        "reads":   {"hifi": str(reads_fq), "technology": "hifi"},
        "local_consensus": {"apply_genes": "all", "apply_without_review": True,
                        "flank_bp": 200, "min_mq": 20, "min_depth": 5,
                            "maj_freq": 0.70, "threads": 8},
    }
    entries = repair_cds_local_consensus(config, record, problems, d, mode="apply")
    return entries, record


def main():
    tmp = Path(sys.argv[1] if len(sys.argv) > 1 else "output_test/scaffold_mismatch")
    tmp.mkdir(parents=True, exist_ok=True)
    rng = random.Random(23)

    truth, coords = build_molecule(rng)
    ref_gb = tmp / "reference.gb"
    write_gb(ref_gb, truth, coords, "ref")
    reads_fq = tmp / "reads.fastq"
    write_reads(truth, reads_fq, rng)

    asm_ok,   coords_ok   = frameshift(truth, coords, rng)
    asm_bad, coords_bad = frameshift(diverge(truth, rng), coords, rng)

    failures = []
    for label, asm, crd, expect_signal in (
        ("scaffold_correct", asm_ok,   coords_ok,   False),
        ("scaffold_wrong",   asm_bad,  coords_bad, True),
    ):
        entries, _rec = run_case(tmp, label, asm, crd, reads_fq, ref_gb)
        sc = [e for e in entries if e["gene"] == "(scaffold)"]
        genes = [e for e in entries if e["gene"] != "(scaffold)"]
        applied = [e for e in genes if e["action"] == "APPLIED"]
        stops = sum((e.get("candidate") or {}).get("internal_stops") or 0 for e in applied)
        ids = [e["evidence"].get("scaffold_identity_pct") for e in genes]
        ids = [v for v in ids if v is not None]
        med = sorted(ids)[len(ids) // 2] if ids else None

        ok_signal = (len(sc) == 1) if expect_signal else (len(sc) == 0)
        ok_level = (not sc) or sc[0]["action"] == "DIAGNOSE_ONLY"
        ok_repair = len(applied) == len(GENES) and stops == 0
        mark = "OK  " if (ok_signal and ok_level and ok_repair) else "FAIL"
        print(f"{mark} {label:17s} median identity {med}% | "
              f"{len(applied)}/{len(GENES)} APPLIED, {stops} stops | "
              f"SCAFFOLD_MISMATCH: {len(sc)} (expected {int(expect_signal)})")
        if not ok_signal:
            failures.append(f"{label}: {len(sc)} SCAFFOLD_MISMATCH entries, "
                          f"expected {int(expect_signal)} (median {med}%)")
        if not ok_level:
            failures.append(f"{label}: action {sc[0]['action']}, expected DIAGNOSE_ONLY")
        if not ok_repair:
            failures.append(f"{label}: {len(applied)}/{len(GENES)} APPLIED with {stops} "
                          f"internal stops — the diagnosis must not change the repair")

    print(f"\n{'TEST OK' if not failures else 'TEST FAILED'}")
    for f in failures:
        print(f"  - {f}")
    sys.exit(len(failures))


if __name__ == "__main__":
    main()
