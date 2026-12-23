#!/bin/bash
# E1 for one dataset, one annotated input, one mode.
# usage: run_e1.sh <label> <input.gb> <reads.fastq.gz> <reference.gb> <genetic_code> <suggest|apply> <outroot>
# Runs the MitoCurator code of this checkout (PYTHONPATH), with the tools of the
# conda env "mitocurator" (fixed versions; check `tools` in the audit log).
# MITFI_JAR must point to MiTFi's mitfi.jar. Optional, per dataset:
#   GB_DIVISION (default INV), READS_TECH (hifi | ont | clr | illumina; default hifi),
#   READS_R2    second mates; with READS_TECH=illumina, <reads.fastq.gz> is the first ones
#   TOPOLOGY    circular (default) | linear, THREADS (default 16)
#   CONSENSUS_CANDIDATE  local_consensus.consensus_candidate: off (default) | rescue | rescue_detect
#   CR_FLANKS   refinement.control_region_flanks as YAML, e.g. '[["tRNA-Pro", "tRNA-Phe"]]'
#               (unset = the pipeline default, the Hymenoptera pair).
set -euo pipefail
label=$1 input_gb=$2 reads=$3 ref_gb=$4 code=$5 mode=$6 outroot=$7
repo=$(cd "$(dirname "$0")/.." && pwd)
# The config takes absolute paths, and the script changes directory before using it.
abs() { echo "$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"; }
input_gb=$(abs "$input_gb") reads=$(abs "$reads") ref_gb=$(abs "$ref_gb")
tech=${READS_TECH:-hifi}
if [ "$tech" = illumina ]; then
  reads_yaml="  illumina_r1: ${reads}
  illumina_r2: $(abs "${READS_R2:?set READS_R2 to the second mates}")"
else
  reads_yaml="  ${tech}: ${reads}"
fi
mkdir -p "$outroot" && outroot=$(cd "$outroot" && pwd)
run=$outroot/${label}_${mode}
mkdir -p "$run"
cfg=$run/config.yaml
cat > "$cfg" <<EOF
project:
  name: ${label}_${mode}
  organism: "benchmark"
  topology: ${TOPOLOGY:-circular}
  genetic_code: ${code}
  gb_division: ${GB_DIVISION:-INV}
  rotate_to: COX1
input:
  mitogenome: ${input_gb}
  reference_gb: ${ref_gb}
output:
  outdir: ${run}/out
reads:
  technology: ${tech}
${reads_yaml}
tools:
  mitfi_jar: ${MITFI_JAR:?set MITFI_JAR to the path of mitfi.jar}
local_consensus:
  enabled: true
  mode: ${mode}
  threads: ${THREADS:-16}
  consensus_candidate: "${CONSENSUS_CANDIDATE:-off}"
  apply_genes: all
  apply_without_review: true
final_molecule:
  enabled: true
EOF
if [ -n "${CR_FLANKS:-}" ]; then
  printf 'refinement:\n  control_region_flanks: %s\n' "$CR_FLANKS" >> "$cfg"
fi
cd "$run"
export PYTHONPATH=$repo
conda run -n mitocurator python -c "import mitocurator; print('mitocurator from', mitocurator.__file__)" | tee run.log
# GNU time records peak memory; without it (macOS) the run goes untimed.
timer=()
/usr/bin/time -v true >/dev/null 2>&1 && timer=(/usr/bin/time -v)
${timer[@]+"${timer[@]}"} conda run -n mitocurator --no-capture-output \
  python -m mitocurator.cli run --config "$cfg" >> run.log 2> time.log
