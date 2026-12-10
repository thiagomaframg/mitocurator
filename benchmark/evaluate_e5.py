"""E5 evaluation (descriptive).

region <truth.fasta> <control_run_out> <run_out>...
    The control region annotated in the error-free control run: composition and tandem
    repeats, and whether it occurs unchanged in the truth and in every run.
atp8 <species_mitogenome.gb> <e5_atp8_outdir> <genetic_code>
    For the input and both arms of e5_atp8.sh: translations against the mitogenome of the
    species, ATP8 status and audit entries, and sequence differences from that mitogenome.
"""
import collections
import json
import sys
from pathlib import Path

from Bio import Align, SeqIO
from Bio.Seq import Seq

NAMES = {"COI": "COX1", "COII": "COX2", "COIII": "COX3", "COB": "CYTB"}


def step(run_out, name):
    """Step directory of a run, whatever its number."""
    return next(Path(run_out).glob(f"*_{name}"))


def fasta(path):
    return str(SeqIO.read(str(path), "fasta").seq).upper()


def occurs(piece, molecule):
    """On either strand of a circular molecule."""
    doubled = molecule + molecule
    return piece in doubled or str(Seq(piece).reverse_complement()) in doubled


def at_rich(run_out):
    row = (step(run_out, "final_molecule") / "at_rich_region.tsv").read_text().split("\n")[1].split("\t")
    return int(row[0]), int(row[1]), int(row[2])


def region(truth_fasta, control, runs):
    molecule = fasta(step(control, "final_molecule") / "final_molecule.fasta")
    start, end, length = at_rich(control)
    cr = (molecule + molecule)[start - 1:start - 1 + length]
    print(f"region {start}..{end}: {length} bp, {100 * (cr.count('A') + cr.count('T')) / length:.1f}% A+T,",
          "in the truth:", occurs(cr, fasta(truth_fasta)))
    kmers = collections.defaultdict(list)
    for i in range(length - 99):
        kmers[cr[i:i + 100]].append(i)
    covered = {j for p in kmers.values() if len(p) > 1 for i in p for j in range(i, i + 100)}
    last, spacing = {}, collections.Counter()
    for i in range(length - 30):
        word = cr[i:i + 31]
        if word in last:
            spacing[i - last[word]] += 1
        last[word] = i
    print(f"exact repeats >= 100 bp cover {100 * len(covered) / length:.0f}%; commonest spacing of repeated "
          f"31-mers: {spacing.most_common(1)[0][0] if spacing else '-'} bp")
    print("run\tfinal_length\tregion_unchanged\tannotated_length")
    unchanged = 0
    for run in runs:
        m = fasta(step(run, "final_molecule") / "final_molecule.fasta")
        same = occurs(cr, m)
        unchanged += same
        print(f"{Path(run).parent.name}\t{len(m)}\t{same}\t{at_rich(run)[2]}")
    print(f"unchanged in {unchanged} of {len(runs)} runs")


def proteins(gb, code):
    rec = SeqIO.read(str(gb), "genbank")
    out = {}
    for f in rec.features:
        if f.type != "CDS":
            continue
        gene = f.qualifiers.get("gene", f.qualifiers.get("product", ["?"]))[0].upper()
        gene = gene.replace("NAD", "ND").replace("ATPASE", "ATP")
        nt = f.extract(rec.seq)
        out[NAMES.get(gene, gene)] = str(nt[:len(nt) // 3 * 3].translate(table=code)).rstrip("*")
    return rec, out


def differences(reference, molecule):
    """Substitutions, inserted and deleted bp of a circular molecule against another one, same strand."""
    for k in range(0, len(molecule) - 30, 40):
        i = (reference + reference).find(molecule[k:k + 30])
        if i >= 0:
            break
    else:
        return "not aligned: no shared 30-mer on this strand"
    aligner = Align.PairwiseAligner(mode="global", match_score=2, mismatch_score=-3,
                                    open_gap_score=-6, extend_gap_score=-0.5)
    # both start at the shared 30-mer: an indel before it must not shift the rotation
    alignment = aligner.align(reference[i:] + reference[:i], molecule[k:] + molecule[:k])[0]
    pairs = list(zip(alignment[0], alignment[1]))
    return (f"substitutions {sum('-' not in p and p[0] != p[1] for p in pairs)}, "
            f"inserted bp {sum(a == '-' for a, _ in pairs)}, deleted bp {sum(b == '-' for _, b in pairs)}")


def atp8(species_gb, outdir, code):
    species, truth = proteins(species_gb, code)
    outdir = Path(outdir)
    entry = SeqIO.read(str(outdir / "input.gb"), "genbank").seq
    arms = {a: outdir / "runs" / f"{a}_apply" / "out" for a in ("noatp8", "atp8")}
    for name, gb in [("input", outdir / "input.gb")] + [
            (a, step(out, "final_molecule") / "final_molecule.gb") for a, out in arms.items()]:
        rec, found = proteins(gb, code)
        different = {g: f"{len(found.get(g, ''))}/{len(aa)} aa" for g, aa in truth.items() if found.get(g) != aa}
        print(f"== {name}: {len(rec.seq)} bp, {len(found)} CDS, ATP8 CDS: {'ATP8' in found}")
        print(f"   translations identical to the species mitogenome: {len(truth) - len(different)} of {len(truth)}",
              different or "")
        if name == "input":
            continue
        print("   sequence unchanged from the input:",
              len(rec.seq) == len(entry) and occurs(str(rec.seq).upper(), str(entry).upper()))
        print("   against the species mitogenome:", differences(str(species.seq).upper(), str(rec.seq).upper()))
        for line in open(step(arms[name], "refinement") / "expected_gene_set.tsv"):
            if line.startswith("ATP8"):
                print("   expected gene set:", line.rstrip())
        for line in open(step(arms[name], "local_consensus") / "audit_log.jsonl"):
            e = json.loads(line)
            print("   audit:", e["gene"], e["problem"], e["action"])


if __name__ == "__main__":
    if sys.argv[1] == "region":
        region(sys.argv[2], sys.argv[3], sys.argv[4:])
    elif sys.argv[1] == "atp8":
        atp8(sys.argv[2], sys.argv[3], int(sys.argv[4]))
    else:
        sys.exit(__doc__)
