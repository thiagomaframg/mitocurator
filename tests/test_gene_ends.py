#!/usr/bin/env python3
"""Standalone test: gene ends past the reference protein's length.

The reads used to be cut at exactly the reference protein's length, so a gene
longer than the reference could not come out whole (stingless bee COX1 520 codons
for 521, ND4L 90 for 91). They are now cut READ_MARGIN_CODONS wider, a candidate
without a stop runs on to the first one the consensus has (_extend_to_stop), and
each end of the splice is placed on its own.

Synthetic molecule; the reads are the truth and the repaired molecule has to equal
it. In the assembly every gene has substitutions near both ends, so no end is
found by exact match unless said otherwise.

  LONG3 (+) the reference lacks the last sense codon. Internal stop.
  LONG5 (−) the gene starts ATA ATT and the reference lacks a codon inside it, so
            a window of the reference's length starting one codon late fits too
            (stingless bee ND4L).
  TSTOP (+) ends in a T completed by polyadenylation, right before a tRNA that
            starts AA: the reads read TAA there. The CDS has to end in the T and
            the tRNA stay as it was.
  JUNK3 (−) the assembly's last 60 nt before the stop are unrelated sequence: that
            end stays on the anchor, which stops before the stop, and the
            assembly's stop must not be left beside the candidate's.
"""
import random
import sys
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

sys.path.insert(0, str(Path(__file__).parent.parent))
from mitocurator.local_consensus import (READ_MARGIN_CODONS, _extend_to_stop,
                                         repair_cds_local_consensus)

CODE     = 5
STOPS    = {"TAA", "TAG"}
GENE_NT  = 720
SPACER   = 400
TRNA_NT  = 68
READ_LEN = 1200
COVER    = 70
ERR_RATE = 0.001
GENES    = {"LONG3": 1, "LONG5": -1, "TSTOP": 1, "JUNK3": -1}


def rc(s: str) -> str:
    return str(Seq(s).reverse_complement())


def codons(n: int, rng: random.Random) -> str:
    out = []
    while len(out) < n:
        c = "".join(rng.choice("ACGT") for _ in range(3))
        if c not in STOPS:
            out.append(c)
    return "".join(out)


def substitute(cds: str, positions: list[int]) -> str:
    """One substitution in each codon at positions (nt offset), never making a stop."""
    s = cds
    for p in positions:
        p -= p % 3
        new = next(s[p] + s[p + 1] + b for b in "ACGT"
                   if b != s[p + 2] and s[p] + s[p + 1] + b not in STOPS)
        s = s[:p] + new + s[p + 3:]
    return s


def write_gb(path: Path, seq: str, feats: list, name: str):
    rec = SeqRecord(Seq(seq), id=name, name=name, description=name,
                    annotations={"molecule_type": "DNA", "topology": "circular"})
    for gene, a, b, strand, ftype in feats:
        rec.features.append(SeqFeature(FeatureLocation(a, b, strand=strand),
                                       type=ftype, qualifiers={"gene": [gene]}))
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


def check_extend(failures: list):
    body = "ATG" + "GCT" * 10
    far = "GCT" * READ_MARGIN_CODONS
    for label, tail, want in (("already stopped", None, body + "TAA"),
                              ("stop one codon on", "TATTAAGCT", body + "TATTAA"),
                              ("last codon of the margin", far[3:] + "TAA", body + far[3:] + "TAA"),
                              ("beyond the margin", far + "TAA", body),
                              ("an N first", "GCNTAA", body),
                              ("consensus ends", "GCTTA", body)):
        cand = body + "TAA" if tail is None else body
        consensus = "CC" + body + ("TAAGG" if tail is None else tail)
        got = _extend_to_stop(consensus, cand, CODE)
        print(f"{'OK  ' if got == want else 'FAIL'} _extend_to_stop, {label}")
        if got != want:
            failures.append(f"_extend_to_stop {label}: {got[len(body):]!r}")


def main():
    tmp = Path(sys.argv[1] if len(sys.argv) > 1 else "output_test/gene_ends")
    tmp.mkdir(parents=True, exist_ok=True)
    rng = random.Random(31)
    failures: list = []
    check_extend(failures)

    sense = GENE_NT // 3 - 1
    genes = {
        "LONG3": "ATG" + codons(sense - 1, rng) + "TAA",
        "LONG5": "ATAATT" + codons(sense - 2, rng) + "TAA",
        "TSTOP": "ATG" + codons(sense - 1, rng) + "T",
        "JUNK3": "ATG" + codons(sense - 1, rng) + "TAA",
    }
    ref_genes = dict(genes)
    ref_genes["LONG3"] = genes["LONG3"][:-6]
    ref_genes["LONG5"] = genes["LONG5"][:150] + genes["LONG5"][153:]
    trna = "AA" + "".join(rng.choice("ACGT") for _ in range(TRNA_NT - 2))

    asm_genes = {}
    for gene, cds in genes.items():
        ends = [7, 22, len(cds) - 26, len(cds) - 11]
        asm_genes[gene] = substitute(cds, ends)
    p = 3 * 100
    asm_genes["LONG3"] = asm_genes["LONG3"][:p] + "TAA" + asm_genes["LONG3"][p + 3:]
    j = asm_genes["JUNK3"]
    asm_genes["JUNK3"] = j[:-63] + codons(20, rng) + j[-3:]
    asm_genes["TSTOP"] = genes["TSTOP"]

    spacers = ["".join(rng.choice("AT") for _ in range(SPACER)) for _ in range(5)]

    def build(source: dict):
        mol, coords = spacers[0], {}
        for k, (gene, strand) in enumerate(GENES.items()):
            s = source[gene] if strand == 1 else rc(source[gene])
            coords[gene] = (len(mol), len(mol) + len(s))
            mol += s + (trna if gene == "TSTOP" else "") + spacers[k + 1]
        return mol, coords

    truth, coords = build(genes)
    asm, asm_coords = build(asm_genes)
    ref_mol, ref_coords = build(ref_genes)

    def feats(cc, with_trna=True):
        out = [(g, a, b, GENES[g], "CDS") for g, (a, b) in cc.items()]
        if with_trna:
            end = cc["TSTOP"][1]
            out.append(("tRNA-Gly", end, end + TRNA_NT, 1, "tRNA"))
        return out

    ref_gb, asm_gb, reads_fq = tmp / "reference.gb", tmp / "assembly.gb", tmp / "reads.fastq"
    write_gb(ref_gb, ref_mol, feats(ref_coords, False), "ref")
    write_gb(asm_gb, asm, feats(asm_coords), "synth")
    write_reads(truth, reads_fq, rng)
    record, = SeqIO.parse(str(asm_gb), "genbank")

    problems = [{"gene": g, "start": a + 1, "end": b,
                 "strand": "+" if GENES[g] == 1 else "-",
                 "internal_stop_count": 1 if g == "LONG3" else 0,
                 "problem_reason": "COORD_SHIFT"}
                for g, (a, b) in asm_coords.items()]
    config = {
        "project": {"name": "gene_ends", "genetic_code": CODE},
        "input":   {"mitogenome": str(asm_gb), "reference_gb": str(ref_gb)},
        "output":  {"outdir": str(tmp)},
        "reads":   {"hifi": str(reads_fq), "technology": "hifi"},
        "local_consensus": {"apply_genes": "all", "apply_without_review": True,
                        "flank_bp": 200, "min_mq": 20, "min_depth": 5,
                            "maj_freq": 0.70, "threads": 8},
    }
    entries = repair_cds_local_consensus(config, record, problems, tmp, mode="apply")

    by_gene = {e["gene"]: e for e in entries if e["gene"] in GENES}
    written = {f.qualifiers["gene"][0]: str(f.extract(record.seq))
               for f in record.features if f.type == "CDS"}
    for gene, cds in genes.items():
        e = by_gene.get(gene, {})
        ev = e.get("evidence", {})
        got = written.get(gene, "")
        ok = e.get("action") == "APPLIED" and got == cds
        print(f"{'OK  ' if ok else 'FAIL'} {gene}: {e.get('action')} {len(got)} nt "
              f"(truth {len(cds)}), {ev.get('splice_footprint')}")
        if not ok:
            failures.append(f"{gene}: {e.get('action')}, CDS {len(got)} nt ending "
                            f"{got[-6:]}, truth {len(cds)} nt ending {cds[-6:]}")
    footprint = by_gene.get("JUNK3", {}).get("evidence", {}).get("splice_footprint")
    if footprint != "one_end_anchored":
        failures.append(f"JUNK3: splice_footprint {footprint}, expected one_end_anchored")
    trnas = [str(f.extract(record.seq)) for f in record.features if f.type == "tRNA"]
    if trnas != [trna]:
        failures.append("the tRNA after TSTOP changed")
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
