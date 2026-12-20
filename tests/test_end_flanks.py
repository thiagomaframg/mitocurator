#!/usr/bin/env python3
"""Standalone test: placing a gene end must not delete, duplicate or drop bases.

Synthetic circular molecule, written linearized inside the gene WRAP; the reads are
the truth and the repaired molecule has to equal it. The cases come from the
benchmark grid (2026-11-27).

  LOSTP (+) the assembly lost the stop. The bases that follow differ from it by one,
  LOSTM (−) so aligning the end of the gene alone takes them for the stop and the
            splice deletes them (M. javanica COX2).
  START (+) the assembly lost the start codon; the same on the 5′ end.
  INRNA (+) ends in a T before a tRNA, and the reads give an in-frame stop further
            on, inside the tRNA: the CDS ends in the T (G. vulgaris CYTB).
  OVER  (+) the gene's own stop, as long as the reference, lies inside the tRNA
            annotation: it stays.
  WRAP  (+) its last 4 nt are at the start of the linear molecule, and it has an
            internal stop. The repair must not copy the overhang to the other end
            (G. jameensis ND2).
"""
import random
import sys
from pathlib import Path

from Bio import SeqIO

sys.path.insert(0, str(Path(__file__).parent.parent))
sys.path.insert(0, str(Path(__file__).parent))
from mitocurator.local_consensus import repair_cds_local_consensus
from test_gene_ends import (CODE, COVER, ERR_RATE, READ_LEN, codons, rc,
                            substitute, write_gb)

GENE_NT  = 720
SPACER   = 360
OVERHANG = 4
GENES    = {"LOSTP": 1, "LOSTM": -1, "START": 1, "INRNA": 1, "OVER": 1, "WRAP": 1}


def dna(n: int, rng: random.Random) -> str:
    return "".join(rng.choice("ACGT") for _ in range(n))


def write_circular_reads(source: str, path: Path, rng):
    twice = source + source
    with open(path, "w") as fh:
        for i in range(int(COVER * len(source) / READ_LEN)):
            start = rng.randrange(len(source))
            bases = list(twice[start:start + READ_LEN])
            for j in range(len(bases)):
                if rng.random() < ERR_RATE:
                    bases[j] = rng.choice("ACGT")
            s = "".join(bases)
            fh.write(f"@r{i}\n{s}\n+\n{'I' * len(s)}\n")


def main():
    tmp = Path(sys.argv[1] if len(sys.argv) > 1 else "output_test/end_flanks")
    tmp.mkdir(parents=True, exist_ok=True)
    rng = random.Random(47)
    sense = GENE_NT // 3 - 1

    genes = {g: "ATG" + codons(sense - 1, rng) + "TAA" for g in GENES}
    genes["LOSTP"] = genes["LOSTP"][:-3] + "TAG"
    genes["LOSTM"] = genes["LOSTM"][:-3] + "TAG"
    genes["INRNA"] = genes["INRNA"][:-3] + "T"
    # What follows a lost stop, or precedes a lost start, matches that codon in two
    # of its three bases. Both sides are in the gene's direction.
    before, after = {}, {}
    after["LOSTP"] = "TCG" + dna(40, rng)                    # stop TAG
    before["LOSTM"] = rc("TCG" + dna(40, rng))               # stop TAG, minus strand
    before["START"] = dna(40, rng) + "ACG"                   # start ATG
    # "T" + "GC" makes a sense codon; the next one, TAA, is wholly inside the tRNA.
    after["INRNA"] = "GCTAA" + dna(63, rng)
    after["OVER"] = dna(66, rng)
    spacers = [dna(SPACER, rng) for _ in GENES]

    errors = {g: substitute(genes[g], [7, 22]) for g in GENES}
    p = 3 * 100
    errors["LOSTP"] = errors["LOSTP"][:-3]
    errors["LOSTM"] = errors["LOSTM"][:-3]
    errors["START"] = substitute(genes["START"], [len(genes["START"]) - 11])[3:]
    errors["INRNA"] = substitute(genes["INRNA"][:-1], [7, 22]) + "T"
    errors["WRAP"] = genes["WRAP"][:p] + "TAA" + genes["WRAP"][p + 3:]

    def build(source: dict):
        """Molecule linearized inside WRAP (the last gene): its last OVERHANG nt
        open it, so its annotation stops at the end of the sequence."""
        mol, coords, rnas = "", {}, []
        for spacer, (gene, strand) in zip(spacers, GENES.items()):
            mol += spacer + before.get(gene, "")
            s = source[gene] if strand == 1 else rc(source[gene])
            coords[gene] = (len(mol), len(mol) + len(s))
            mol += s
            if gene == "INRNA":
                rnas.append(("tRNA-Gly", len(mol), len(mol) + len(after[gene])))
            if gene == "OVER":     # annotated from 2 nt before the stop
                rnas.append(("tRNA-Ala", len(mol) - 5, len(mol) + len(after[gene])))
            mol += after.get(gene, "")
        cut = len(mol) - OVERHANG
        coords = {g: (a + OVERHANG, b + OVERHANG) for g, (a, b) in coords.items()}
        coords["WRAP"] = (coords["WRAP"][0], len(mol))
        rnas = [(g, a + OVERHANG, b + OVERHANG) for g, a, b in rnas]
        return mol[cut:] + mol[:cut], coords, rnas

    truth, _, _ = build(genes)
    asm, asm_coords, asm_rnas = build(errors)

    # The reference holds every gene whole (INRNA without its T).
    ref_seq, ref_feats = "", []
    for g in GENES:
        body = genes[g][:-1] if g == "INRNA" else genes[g]
        ref_feats.append((g, len(ref_seq), len(ref_seq) + len(body), 1, "CDS"))
        ref_seq += body + dna(50, rng)

    ref_gb, asm_gb, reads_fq = tmp / "reference.gb", tmp / "assembly.gb", tmp / "reads.fastq"
    write_gb(ref_gb, ref_seq, ref_feats, "ref")
    write_gb(asm_gb, asm,
             [(g, a, b, GENES[g], "CDS") for g, (a, b) in asm_coords.items()]
             + [(g, a, b, 1, "tRNA") for g, a, b in asm_rnas], "synth")
    write_circular_reads(truth, reads_fq, rng)
    record, = SeqIO.parse(str(asm_gb), "genbank")

    problems = [{"gene": g, "start": a + 1, "end": b,
                 "strand": "+" if GENES[g] == 1 else "-",
                 "internal_stop_count": 1 if g == "WRAP" else 0,
                 "problem_reason": "COORD_SHIFT"}
                for g, (a, b) in asm_coords.items()]
    config = {
        "project": {"name": "end_flanks", "genetic_code": CODE, "topology": "circular"},
        "input":   {"mitogenome": str(asm_gb), "reference_gb": str(ref_gb)},
        "output":  {"outdir": str(tmp)},
        "reads":   {"hifi": str(reads_fq), "technology": "hifi"},
        "local_consensus": {"apply_genes": "all", "apply_without_review": True,
                        "flank_bp": 200, "min_mq": 20, "min_depth": 5,
                            "maj_freq": 0.70, "threads": 8},
    }
    entries = repair_cds_local_consensus(config, record, problems, tmp, mode="apply")

    failures: list = []
    by_gene = {e["gene"]: e for e in entries if e["gene"] in GENES}
    written = {f.qualifiers["gene"][0]: str(f.extract(record.seq))
               for f in record.features if f.type == "CDS"}
    want = dict(genes)
    # WRAP leaves the linear molecule: what is annotated ends inside it.
    want["WRAP"] = None
    for gene, cds in want.items():
        e = by_gene.get(gene, {})
        got = written.get(gene, "")
        if cds is None:
            ok = (e.get("action") == "APPLIED" and genes[gene].find(got) >= 0
                  and len(got) >= len(genes[gene]) - 3 * 5)
        else:
            ok = e.get("action") == "APPLIED" and got == cds
        print(f"{'OK  ' if ok else 'FAIL'} {gene}: {e.get('action')} {len(got)} nt "
              f"(truth {len(genes[gene])}), {e.get('evidence', {}).get('splice_footprint')}")
        if not ok:
            failures.append(f"{gene}: {e.get('action')}, CDS {len(got)} nt "
                            f"{got[:6]}..{got[-6:]}, truth {len(genes[gene])} nt "
                            f"{genes[gene][:6]}..{genes[gene][-6:]}")
    # The CDS can be right while the splice ate or copied bases beside it.
    twice, out = truth + truth, str(record.seq) * 2
    for gene, strand in GENES.items():
        s = genes[gene] if strand == 1 else rc(genes[gene])
        i = twice.index(s)
        around = twice[i - 30 + len(truth):i + len(s) + 30 + len(truth)] \
            if i < 30 else twice[i - 30:i + len(s) + 30]
        ok = around in out
        print(f"{'OK  ' if ok else 'FAIL'} {gene}: the 30 nt on each side kept")
        if not ok:
            failures.append(f"{gene}: bases beside the gene deleted or copied")
    ok = str(record.seq) == truth
    print(f"{'OK  ' if ok else 'FAIL'} molecule equals the truth "
          f"({len(record.seq)} nt, truth {len(truth)})")
    if not ok:
        failures.append("the repaired molecule differs from the truth")

    print(f"\n{'TEST OK' if not failures else 'TEST FAILED'}")
    for f in failures:
        print(f"  - {f}")
    sys.exit(len(failures))


if __name__ == "__main__":
    main()
