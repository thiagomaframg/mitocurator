#!/bin/bash
# Prepare one benchmark dataset: truth and reference from NCBI, reads subsampled
# straight out of fasterq-dump (the whole run is never written), and the truth V
# annotated by MitoFinder (its CDS coordinates are used only by the injection and
# the evaluation, never by the pipeline).
# usage: prepare_dataset.sh <outdir> <truth_acc> <reference_acc> <genetic_code> <run_acc>...
# Env: MITOFINDER (path to the mitofinder script), MITOFINDER_PY2_BIN (bin dir of
#      its Python 2.7 env), FRACTION (default 0.10), SEED (default 11), THREADS (8).
set -euo pipefail
out=$1 truth=$2 ref=$3 code=$4; shift 4
mkdir -p "$out" && out=$(cd "$out" && pwd)   # the script changes directory below
fraction=${FRACTION:-0.10} seed=${SEED:-11} threads=${THREADS:-8}
mkdir -p "$out"/{refs,sra,reads,annot_V}

cd "$out/refs"
for acc in "$truth" "$ref"; do
  [ -s "$acc.gb" ] || efetch -db nuccore -id "$acc" -format gbwithparts > "$acc.gb"
  grep -q "^//" "$acc.gb" || { echo "incomplete download: $acc" >&2; exit 1; }
done

reads=$out/reads/subsample_s${seed}.fastq.gz
params="fraction=$fraction seed=$seed runs=$*"
if [ -s "$reads" ] && [ -s "$reads.params" ] && [ "$(cat "$reads.params")" != "$params" ]; then
  echo "$reads was made with $(cat "$reads.params"), not $params: remove it or use another outdir" >&2
  exit 1
elif [ -s "$reads" ] && [ ! -s "$reads.params" ]; then
  echo "WARNING: $reads has no record of its fraction and runs; reused as it is" >&2
fi
if [ ! -s "$reads" ]; then
  for run in "$@"; do
    prefetch "$run" --max-size u -O "$out/sra" > "$out/sra/prefetch_$run.log" 2>&1
    fasterq-dump --split-spot -Z -e "$threads" -t "$out/reads/tmp" \
      "$out/sra/$run/$run.sra" 2> "$out/reads/fqd_$run.log"
  done | seqtk sample -s "$seed" - "$fraction" | gzip -1 > "$reads.part"
  mv "$reads.part" "$reads"
  echo "$params" > "$reads.params"
  rm -rf "$out/reads/tmp"
fi
{ fasterq-dump --version 2>&1 | grep -m1 . || true; seqtk 2>&1 | grep Version || true; } > "$out/reads/versions.txt"
zcat "$reads" | awk 'NR%4==2{n++; b+=length($0)} END{print n" reads\t"b" bp"}' > "$out/reads/stats.txt"

cd "$out/annot_V"
python3 -c "
from Bio import SeqIO
r = SeqIO.read('$out/refs/$truth.gb', 'genbank')
open('V.fasta', 'w').write('>V_$truth\n' + str(r.seq).upper() + '\n')"
if [ ! -s V_mitofinder.gb ]; then
  PATH=${MITOFINDER_PY2_BIN:?}:$PATH python2 "${MITOFINDER:?}" -j V_mitofinder -a V.fasta \
    -r "$out/refs/$ref.gb" -o "$code" -p "$threads" -t mitfi > mf.log 2>&1
  cp V_mitofinder/V_mitofinder_MitoFinder_mitfi_Final_Results/V_mitofinder_mtDNA_contig.gb V_mitofinder.gb
fi
echo "ready: $out ($(cat "$out/reads/stats.txt"))"
