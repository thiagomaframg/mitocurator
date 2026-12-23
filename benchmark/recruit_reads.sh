#!/bin/bash
# Mitochondrial (and NUMT) reads of a whole-genome run, cut to one depth, for the Illumina benchmark.
# The pipeline maps every read once per gene; with 38 GB of FASTQ per mate the grid would not finish.
# A read is kept when it, or its mate, aligns to the truth V, at any identity and mapping quality, so
# nuclear copies stay in; no read is dropped for disagreeing with V.
# usage: recruit_reads.sh <outdir> <truth.fasta> <hifi | illumina> <depth> <reads | R1> [<R2>]
# Env: THREADS (default 8), SEED (default 11).
# Writes all.fastq.gz or all_R{1,2}.fastq.gz, the subsample sub.* and depth.tsv (aligned bases / length of V).
set -euo pipefail
out=$1 truth=$2 tech=$3 depth=$4 r1=$5 r2=${6:-}
t=${THREADS:-8} seed=${SEED:-11}
mkdir -p "$out"
# V plus its first 500 nt, so that reads over the origin align.
python3 - "$truth" "$out/bait.fasta" <<'P'
import sys
s = "".join(l.strip() for l in open(sys.argv[1]) if l[0] != ">").upper()
open(sys.argv[2], "w").write(f">V\n{s + s[:500]}\n")
P
len=$(($(grep -v '>' "$out/bait.fasta" | tr -d '\n' | wc -c) - 500))
if [ "$tech" = illumina ]; then
  minimap2 -t "$t" -ax sr "$out/bait.fasta" "$r1" "$r2" 2> "$out/minimap2.log" \
    | samtools view -u -G 12 -F 0x900 - | samtools collate -O -u - "$out/tmp" \
    | samtools view -h -b -o "$out/all.bam" -
  samtools fastq -N -1 "$out/all_R1.fastq.gz" -2 "$out/all_R2.fastq.gz" -0 /dev/null -s /dev/null "$out/all.bam" 2> /dev/null
  files="all_R1 all_R2"
else
  minimap2 -t "$t" -ax map-hifi "$out/bait.fasta" "$r1" 2> "$out/minimap2.log" | samtools view -b -F 0x904 -o "$out/all.bam" -
  samtools fastq "$out/all.bam" 2> /dev/null | gzip -1 > "$out/all.fastq.gz"
  files=all
fi
full=$(samtools view -F 0x904 "$out/all.bam" | awk -v L="$len" '{c=$6; while (match(c, /[0-9]+[MIDNSHP=X]/)) {
  n=substr(c,RSTART,RLENGTH-1); o=substr(c,RSTART+RLENGTH-1,1); if (o=="M") b+=n; c=substr(c,RSTART+RLENGTH)}} END{printf "%.1f", b/L}')
frac=$(awk -v d="$depth" -v f="$full" 'BEGIN{x=d/f; print (x>1?1:x)}')
for f in $files; do
  # seqtk reads a fraction of 1 as "one read"
  if [ "$frac" = 1 ]; then cp "$out/$f.fastq.gz" "$out/${f/all/sub}.fastq.gz"
  else seqtk sample -s "$seed" "$out/$f.fastq.gz" "$frac" | gzip -1 > "$out/${f/all/sub}.fastq.gz"; fi
done
rm "$out/all.bam"
printf 'full_depth\t%s\nfraction\t%s\nreads\t%s %s\n' "$full" "$frac" "$r1" "$r2" | tee "$out/depth.tsv"
