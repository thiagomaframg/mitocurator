#!/bin/bash
# One E6 case: the same input as an E1 case (n injected errors, annotated with MitoFinder), run in
# apply mode twice, with local_consensus.consensus_candidate off and rescue_detect; both are scored.
# ARMS restricts the settings run, e.g. ARMS=off (analyze_e6.py needs both; analyze_illumina.py only off).
# usage: e6_case.sh <dataset_dir> <truth.fasta> <truth_cds.gb> <reference.gb> <reads> <genetic_code> <n_errors> <seed>
# <dataset_dir> is named <species>_<technology> (e.g. larus_fuscus_hifi); analyze_e6.py relies on it.
# <truth.fasta> is the deposited mitogenome after vstar_scan.py. Cases of E6: n_errors 0 with seed 1
# (control) and n_errors 1, 3, 5 and 10 with seeds 1 to 10.
# Env: as e1_case.sh; GB_DIVISION, CR_FLANKS, READS_TECH, READS_R2, TOPOLOGY and THREADS as in run_e1.sh.
# Writes under <dataset_dir>/e1/{keys,inputs,annot,runs_<setting>,eval_<setting>}, label g_e<n>_s<seed>.
# A case already scored with every setting is skipped, so the grid can be resumed.
set -euo pipefail
D=$1 truth=$2 truth_cds=$3 ref=$4 reads=$5 code=$6 n=$7 seed=$8
here=$(cd "$(dirname "$0")" && pwd)
tag=g_e${n}_s${seed}
lab=${tag}_mitofinder
arms=${ARMS:-off rescue_detect}
missing=0
for arm in $arms; do [ -s "$D/e1/eval_$arm/$lab.genome.tsv" ] || missing=1; done
[ $missing = 0 ] && { echo "$tag: already scored"; exit 0; }
mkdir -p "$D/e1"/{keys,inputs,annot}

conda run -n mitocurator python "$here/inject_errors.py" --cds-gb "$truth_cds" \
  --n-errors "$n" --seed "$seed" --genetic-code "$code" \
  --out-fasta "$D/e1/keys/$tag.fasta" --out-tsv "$D/e1/keys/$tag.tsv" > /dev/null

a=$D/e1/annot/$tag
rm -rf "$a"; mkdir -p "$a"
(cd "$a" && PATH=${MITOFINDER_PY2_BIN:?}:$PATH python2 "${MITOFINDER:?}" -j "$tag" \
  -a "$D/e1/keys/$tag.fasta" -r "$ref" -o "$code" -p "${THREADS:-8}" -t mitfi > mf.log 2>&1)
cp "$a/$tag/${tag}_MitoFinder_mitfi_Final_Results/${tag}_mtDNA_contig.gb" "$D/e1/inputs/$lab.gb"

for arm in $arms; do
  runs=$D/e1/runs_$arm
  mkdir -p "$runs" "$D/e1/eval_$arm"
  # The audit log is appended to: a rerun into the old directory keeps the old
  # entries, and evaluate.py would count them.
  rm -rf "${runs:?}/${lab:?}_apply"
  CONSENSUS_CANDIDATE=$arm "$here/run_e1.sh" "$lab" "$D/e1/inputs/$lab.gb" "$reads" "$ref" "$code" apply "$runs" > /dev/null
  conda run -n mitocurator python "$here/evaluate.py" --truth-fasta "$truth" \
    --truth-cds-gb "$truth_cds" --key "$D/e1/keys/$tag.tsv" \
    --run-dir "$runs/${lab}_apply/out" --genetic-code "$code" --label "$(basename "$D")_${lab}_$arm" \
    --out "$D/e1/eval_$arm/$lab.tsv" --out-genome "$D/e1/eval_$arm/$lab.genome.tsv" > /dev/null
done
echo "$tag: done"
