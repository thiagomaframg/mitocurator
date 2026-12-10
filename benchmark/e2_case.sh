#!/bin/bash
# One E2 case: a raw ONT assembly (A0), its global polish (A1: Racon, then Medaka),
# and MitoCurator (apply, automatic) on each (A2, A3; A2rd, A3rd with consensus_candidate
# rescue_detect), scored against V*.
# usage: e2_case.sh <case_dir> <truth.fasta> <truth_cds.gb> <reference.gb> <genetic_code>
# <case_dir> holds a0.fasta and reads.fastq.gz (the reads the assembly was made from).
# Env: MITOFINDER, MITOFINDER_PY2_BIN, MITFI_JAR; GB_DIVISION, CR_FLANKS as in run_e1.sh.
#   MEDAKA_MODEL  model matching the run's chemistry and basecaller (unset = Medaka's default)
#   MINIMAP2      minimap2 for the polishing alignment (default: the one on PATH)
# Needs conda on PATH (envs "medaka" and "mitocurator") and racon.
# Resumable: a finished step is not redone.
set -euo pipefail
# absolute paths: MitoFinder and run_e1.sh run from other directories
C=$(realpath "$1") truth=$(realpath "$2") truth_cds=$(realpath "$3") ref=$(realpath "$4") code=$5
here=$(cd "$(dirname "$0")" && pwd)
reads=$C/reads.fastq.gz

# A1: Racon (1 round) then Medaka
if [ ! -s $C/a1.fasta ]; then
  mkdir -p $C/polish
  ${MINIMAP2:-minimap2} -ax map-ont -t 8 $C/a0.fasta $reads > $C/polish/r1.sam 2> $C/polish/mm.log
  racon -t 8 $reads $C/polish/r1.sam $C/a0.fasta > $C/polish/racon.fasta 2> $C/polish/racon.log
  conda run -n medaka medaka_consensus -i $reads -d $C/polish/racon.fasta -o $C/polish/medaka ${MEDAKA_MODEL:+-m $MEDAKA_MODEL} -t 8 > $C/polish/medaka.log 2>&1
  cp $C/polish/medaka/consensus.fasta $C/a1.fasta
fi

for arm in a0 a1; do
  if [ ! -s $C/$arm.input.gb ]; then
    rm -rf $C/annot_$arm; mkdir -p $C/annot_$arm
    (cd $C/annot_$arm && PATH=${MITOFINDER_PY2_BIN:?}:$PATH python2 "${MITOFINDER:?}" -j $arm \
      -a $C/$arm.fasta -r "$ref" -o "$code" -p 8 -t mitfi > mf.log 2>&1)
    cp $C/annot_$arm/$arm/${arm}_MitoFinder_mitfi_Final_Results/${arm}_mtDNA_contig.gb $C/$arm.input.gb
  fi
  # default settings, then consensus_candidate=rescue_detect (racon consensus as a second candidate)
  [ -s $C/${arm}_apply/out/07_final_molecule/final_molecule.gb ] ||
    READS_TECH=ont "$here/run_e1.sh" $arm $C/$arm.input.gb $reads "$ref" "$code" apply $C > /dev/null
  [ -s $C/${arm}_rd_apply/out/07_final_molecule/final_molecule.gb ] ||
    CONSENSUS_CANDIDATE=rescue_detect READS_TECH=ont "$here/run_e1.sh" ${arm}_rd $C/$arm.input.gb $reads "$ref" "$code" apply $C > /dev/null
done

conda run -n mitocurator python "$here/evaluate_e2.py" --truth-fasta "$truth" --truth-cds-gb "$truth_cds" \
  --out $C/eval_rd.tsv --out-genome $C/eval_rd.genome.tsv \
  A0=$C/a0.fasta A1=$C/a1.fasta A2=$C/a0_apply/out/07_final_molecule/final_molecule.gb \
  A3=$C/a1_apply/out/07_final_molecule/final_molecule.gb \
  A2rd=$C/a0_rd_apply/out/07_final_molecule/final_molecule.gb \
  A3rd=$C/a1_rd_apply/out/07_final_molecule/final_molecule.gb > $C/eval_rd.log
echo "$(basename $C): done"
