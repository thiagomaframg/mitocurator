"""E5: length of a region in each read that carries both of its flanks.

The flanks are the 1,000 bp on each side of start..end (1-based) of a circular molecule.
A read counts when both flanks align on the same strand over >= 800 bp, to within 20 bp of
the region, at the minimum identity; the length is the read stretch between them. The same
measurement on the molecule itself is printed as a control and must return end-start+1.
With --circular the queries are circular molecules (e.g. a deposited mitogenome) rather
than reads, so the region may cross their origin. Needs minimap2 on PATH.
"""
import argparse
import collections
import statistics
import subprocess
import tempfile
from pathlib import Path

from Bio import SeqIO

FLANK = 1000


def measure(flanks, queries, min_identity, circular, threads):
    paf = subprocess.run(["minimap2", "-c", "-x", "map-hifi", "--secondary=no", "-t", str(threads),
                          str(flanks), str(queries)], check=True, capture_output=True, text=True).stdout
    hits = collections.defaultdict(dict)
    for line in paf.splitlines():
        f = line.split("\t")
        query, qlen, qs, qe, strand, flank = f[0], int(f[1]), int(f[2]), int(f[3]), f[4], f[5]
        ts, te, identity = int(f[7]), int(f[8]), int(f[9]) / int(f[10])
        inner = te >= FLANK - 20 if flank == "left" else ts <= 20
        if te - ts < 800 or identity < min_identity or not inner:
            continue
        if flank not in hits[query] or hits[query][flank][0] < identity:
            hits[query][flank] = (identity, qs, qe, strand, qlen, ts, te)
    lengths = {}
    for query, h in hits.items():
        if len(h) < 2 or h["left"][3] != h["right"][3]:
            continue
        (_, lqs, lqe, strand, qlen, _, lte), (_, rqs, rqe, _, _, rts, _) = h["left"], h["right"]
        if strand == "+":
            gap = (rqs - rts) - (lqe + FLANK - lte)
        else:
            gap = (lqs - (FLANK - lte)) - (rqe + rts)
        if circular:
            gap %= qlen
        if gap > 0:
            lengths[query] = gap
    return lengths


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--molecule", required=True, help="FASTA of the circular molecule with the region")
    ap.add_argument("--start", type=int, required=True)
    ap.add_argument("--end", type=int, required=True)
    ap.add_argument("--reads", required=True)
    ap.add_argument("--out", required=True, help="TSV of read and length")
    ap.add_argument("--min-identity", type=float, default=0.99)
    ap.add_argument("--circular", action="store_true")
    ap.add_argument("--threads", type=int, default=16)
    args = ap.parse_args()

    seq = str(SeqIO.read(args.molecule, "fasta").seq).upper()
    region = args.end - args.start + 1
    rest = len(seq) - region
    assert rest >= 2 * FLANK, "the molecule is too short for two flanks"
    # the molecule rotated so that the region sits in the middle
    origin = (args.start - 1 - rest // 2) % len(seq)
    rotated = seq[origin:] + seq[:origin]
    a, z = rest // 2, rest // 2 + region

    with tempfile.TemporaryDirectory() as tmp:
        flanks, control = Path(tmp, "flanks.fa"), Path(tmp, "control.fa")
        flanks.write_text(f">left\n{rotated[a - FLANK:a]}\n>right\n{rotated[z:z + FLANK]}\n")
        control.write_text(f">molecule\n{rotated}\n")
        print("control, on the molecule itself:", measure(flanks, control, 0.99, False, 1).get("molecule"),
              "| region:", region)
        lengths = measure(flanks, args.reads, args.min_identity, args.circular, args.threads)

    with open(args.out, "w") as out:
        out.write("read\tregion_length\n")
        out.writelines(f"{q}\t{n}\n" for q, n in sorted(lengths.items(), key=lambda x: x[1]))
    v = sorted(lengths.values())
    print("reads spanning the region:", len(v))
    if v:
        print("length min/median/max:", v[0], statistics.median(v), v[-1], "| different values:", len(set(v)))
        print("reads within 5/20/50/100 bp of the region:",
              "/".join(str(sum(abs(x - region) <= d for x in v)) for d in (5, 20, 50, 100)))


if __name__ == "__main__":
    main()
