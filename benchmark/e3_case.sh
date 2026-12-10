#!/bin/bash
# One E3 case: an E1 case (5 injected errors) with the reads subsampled to a mitochondrial depth.
# usage: e3_case.sh <outdir> <mito_reads.fastq.gz> <truth.fasta> <truth_cds.gb> <reference.gb> <genetic_code> <depth> <replicate>
# <mito_reads> are the reads of the whole run that map to the reference (never to the truth).
# <depth> is the mitochondrial depth: the fraction of reads drawn is such that their bases
# aligned to the truth are, on average, depth x its length (the rest of a read, e.g. of a
# nuclear read with a NUMT, does not count). The truth is used only to compute that fraction.
# The replicate seeds both the subsample (seqtk) and the injected errors, so a replicate carries
# the same errors at every depth and with every technology. Writes <outdir>/d<depth>/, a dataset
# directory of e1_case.sh.
# Env: as e1_case.sh; READS_TECH (hifi | ont) and CONSENSUS_CANDIDATE as in run_e1.sh.
# Needs seqtk and the conda env "mitocurator" (minimap2).
set -euo pipefail
mito=$(realpath "$2") truth=$(realpath "$3") truth_cds=$(realpath "$4") ref=$(realpath "$5")
code=$6 depth=$7 rep=$8
here=$(cd "$(dirname "$0")" && pwd)
D=$(realpath -m "$1")/d$depth
mkdir -p "$D"
reads=$D/reads_s$rep.fastq.gz

if [ ! -s "$reads" ]; then
  cache=$D/../aligned_bases.txt
  if [ ! -s "$cache" ]; then
    conda run -n mitocurator minimap2 -x "map-${READS_TECH:-hifi}" --secondary=no -t 8 "$truth" "$mito" |
      awk '{s+=$4-$3} END{printf "%.0f", s}' > "$cache.$$"
    mv "$cache.$$" "$cache"
  fi
  bases=$(cat "$cache")
  want=$((depth * $(grep -v '>' "$truth" | tr -d '\n' | wc -c)))
  # no silent fallback to all the reads: the replicates would be the same set
  [ "$want" -lt "$bases" ] || { echo "only $bases aligned bases for $want" >&2; exit 1; }
  seqtk sample -s "$rep" "$mito" "$(python3 -c "print($want/$bases)")" | gzip > "$reads.tmp"
  mv "$reads.tmp" "$reads"
fi
bash "$here/e1_case.sh" "$D" "$truth" "$truth_cds" "$ref" "$reads" "$code" 5 "$rep"
