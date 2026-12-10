#!/bin/bash
# One E1 case: inject n errors with a seed into the truth, annotate V' with
# MitoFinder (the pipeline's input), run suggest and apply, score both.
# usage: e1_case.sh <dataset_dir> <truth.fasta> <truth_cds.gb> <reference.gb> <reads> <genetic_code> <n_errors> <seed>
# Env: MITOFINDER, MITOFINDER_PY2_BIN, MITFI_JAR; GB_DIVISION and CR_FLANKS as in run_e1.sh.
# Writes under <dataset_dir>/e1/{keys,inputs,annot,runs,eval}, label g_e<n>_s<seed>.
# A case already scored in apply mode is skipped, so the grid can be resumed.
set -euo pipefail
D=$1 truth=$2 truth_cds=$3 ref=$4 reads=$5 code=$6 n=$7 seed=$8
here=$(cd "$(dirname "$0")" && pwd)
tag=g_e${n}_s${seed}
lab=${tag}_mitofinder
[ -s "$D/e1/eval/${lab}_apply.genome.tsv" ] && { echo "$tag: already scored"; exit 0; }
mkdir -p "$D/e1"/{keys,inputs,annot,runs,eval}

conda run -n mitocurator python "$here/inject_errors.py" --cds-gb "$truth_cds" \
  --n-errors "$n" --seed "$seed" --genetic-code "$code" \
  --out-fasta "$D/e1/keys/$tag.fasta" --out-tsv "$D/e1/keys/$tag.tsv" > /dev/null

a=$D/e1/annot/$tag
rm -rf "$a"; mkdir -p "$a"
(cd "$a" && PATH=${MITOFINDER_PY2_BIN:?}:$PATH python2 "${MITOFINDER:?}" -j "$tag" \
  -a "$D/e1/keys/$tag.fasta" -r "$ref" -o "$code" -p 8 -t mitfi > mf.log 2>&1)
cp "$a/$tag/${tag}_MitoFinder_mitfi_Final_Results/${tag}_mtDNA_contig.gb" "$D/e1/inputs/$lab.gb"

for m in suggest apply; do
  # The audit log is appended to: a rerun into the old directory keeps the old
  # entries, and evaluate.py would count them.
  rm -rf "${D:?}/e1/runs/${lab:?}_$m"
  "$here/run_e1.sh" "$lab" "$D/e1/inputs/$lab.gb" "$reads" "$ref" "$code" "$m" "$D/e1/runs" > /dev/null
  conda run -n mitocurator python "$here/evaluate.py" --truth-fasta "$truth" \
    --truth-cds-gb "$truth_cds" --key "$D/e1/keys/$tag.tsv" \
    --run-dir "$D/e1/runs/${lab}_$m/out" --genetic-code "$code" --label "$(basename "$D")_${lab}_$m" \
    --out "$D/e1/eval/${lab}_$m.tsv" --out-genome "$D/e1/eval/${lab}_$m.genome.tsv" > /dev/null
done
echo "$tag: done"
