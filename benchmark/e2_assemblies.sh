#!/bin/bash
# E2 inputs for one species: the ONT reads that map to the reference mitogenome (never to the
# truth) are subsampled to 30/50/100x with seeds 1-5, and each subsample is assembled with Flye
# without polishing. The truth is used only for its length.
#   one circular contig within 10% of that length -> <outdir>/e2/<case>/        (E2)
#   one circular contig of 80-90% of that length  -> <outdir>/e2_short/<case>/  (sensitivity)
# usage: e2_assemblies.sh <outdir> <ont_run.fastq.gz> <reference.fasta> <truth.fasta>
# The ONT run, from the SRA:  fasterq-dump --split-spot -Z <accession> | gzip > ont_run.fastq.gz
# Then, for each case directory:
#   e2_case.sh <case_dir> <truth.fasta> <truth_cds.gb> <reference.gb> <genetic_code>
# Env: MINIMAP2, FLYE (default: the ones on PATH), THREADS (default 8). Needs seqtk.
#   GENOME_KB  genome size given to Flye and used for the nominal depth (default: the length of
#              the truth). E2 used the default for every species but V. berus, the first one run,
#              which used 16.4 (the length of its reference).
# E2 used minimap2 2.26, seqtk 1.3 and Flye 2.9.7. Read selection and subsampling are
# reproducible; Flye with several threads is not entirely (rerunning V. berus gave the same
# subsamples and the same 12 cases, 3 of whose assemblies differed in sequence).
# Resumable: a finished step is not redone.
set -euo pipefail
out=$1 run=$2 ref=$3 truth=$4
t=${THREADS:-8}
mkdir -p "$out"

mito=$out/mito_reads.fastq.gz
if [ ! -s "$mito" ]; then
  ${MINIMAP2:-minimap2} -x map-ont -t "$t" "$ref" "$run" 2> "$out/minimap2.log" | cut -f1 | sort -u > "$out/mito_ids.txt"
  seqtk subseq "$run" "$out/mito_ids.txt" | gzip > "$mito.tmp"
  mv "$mito.tmp" "$mito"
fi
bases=$(seqtk comp "$mito" | awk '{s+=$2} END{print s}')
vlen=$(grep -v '>' "$truth" | tr -d '\n' | wc -c)
gl=${GENOME_KB:-$(python3 -c "print(round($vlen/1000,1))")}

printf 'case\tclass\tcontigs(length/circular)\n' > "$out/assemblies.tsv"
for c in 30 50 100; do for s in 1 2 3 4 5; do
  n=c${c}_s$s
  a=$out/asm/$n
  info=$a/flye/assembly_info.txt
  if [ ! -s "$info" ]; then
    mkdir -p "$a"
    frac=$(python3 -c "print(min(1,$c*$gl*1000/$bases))")
    if [ "$frac" = 1 ]; then   # seqtk reads "1" as one read, not as all of them
      gzip -dc "$mito" > "$a/reads.fastq"
    else
      seqtk sample -s $s "$mito" "$frac" > "$a/reads.fastq"
    fi
    ${FLYE:-flye} --nano-raw "$a/reads.fastq" --genome-size "${gl}k" --iterations 0 \
      --out-dir "$a/flye" -t "$t" > "$a/flye.log" 2>&1 || echo "no assembly: $n"
  fi

  class=open contigs=
  if [ -s "$info" ]; then
    contigs=$(awk 'NR>1{printf "%s/%s ", $2, $4}' "$info")
    class=$(awk -v v="$vlen" 'NR>1{k++; l=$2; circ=$4}
      END{if (k==1 && circ=="Y" && l>=0.9*v && l<=1.1*v) print "closed";
          else if (k==1 && circ=="Y" && l>=0.8*v && l<0.9*v) print "short";
          else print "open"}' "$info")
  fi
  printf '%s\t%s\t%s\n' "$n" "$class" "$contigs" >> "$out/assemblies.tsv"

  case $class in
    closed) d=$out/e2/$n ;;
    short)  d=$out/e2_short/$n ;;
    *)      continue ;;
  esac
  mkdir -p "$d"
  [ -s "$d/a0.fasta" ] || cp "$a/flye/assembly.fasta" "$d/a0.fasta"
  [ -s "$d/reads.fastq.gz" ] || gzip -c "$a/reads.fastq" > "$d/reads.fastq.gz"
done; done
echo "$(grep -cP '\tclosed\t' "$out/assemblies.tsv" || true) closed, $(grep -cP '\tshort\t' "$out/assemblies.tsv" || true) short"
