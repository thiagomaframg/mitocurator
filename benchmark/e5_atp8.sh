#!/bin/bash
# E5, absence of a gene: a species without ATP8, run without and with ATP8 in the reference.
# usage: e5_atp8.sh <outdir> <reads.fastq.gz> <reference.gb> <atp8_donor.gb> <genetic_code>
# <reads> is a whole PacBio HiFi run. <reference.gb> is a congener without ATP8 and
# <atp8_donor.gb> any mitogenome with one CDS with /gene="ATP8". The mitogenome of the
# target species never enters here (see evaluate_e5.py).
#   input:      Flye assembly of up to 100x of the reads that map to the reference
#               (preset map-ont, as the reference is of another species), annotated with MitoFinder
#   arm noatp8: apply mode with the reference as it is
#   arm atp8:   the same plus the donor ATP8, so that the gene is expected and searched for
# Both arms use the whole run as reads and locate the control region by the A+T scan alone.
# Env: MITOFINDER, MITOFINDER_PY2_BIN, MITFI_JAR; GB_DIVISION as in run_e1.sh.
# Needs seqtk, flye and the conda env "mitocurator".
set -euo pipefail
O=$(realpath -m "$1") reads=$(realpath "$2") ref=$(realpath "$3") donor=$(realpath "$4") code=$5
here=$(cd "$(dirname "$0")" && pwd)
mc="conda run --no-capture-output -n mitocurator"
mkdir -p "$O"

$mc python - "$ref" "$donor" "$O" <<'EOF'
import sys
from Bio import SeqIO
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

ref_gb, donor_gb, out = sys.argv[1:]
ref = SeqIO.read(ref_gb, "genbank")
SeqIO.write(ref, f"{out}/ref.fasta", "fasta")
donor = SeqIO.read(donor_gb, "genbank")
cds = [f for f in donor.features if f.type == "CDS" and f.qualifiers.get("gene") == ["ATP8"]]
assert len(cds) == 1, "the donor must have one CDS with /gene=ATP8"
seq = cds[0].extract(donor.seq)
atp8 = SeqRecord(seq, id=f"{donor.id}_ATP8", name="donor_ATP8", description=f"ATP8 of {donor.id}",
                 annotations={"molecule_type": "DNA"})
atp8.features = [SeqFeature(FeatureLocation(0, len(seq), strand=1), type="CDS", qualifiers=cds[0].qualifiers)]
SeqIO.write([ref, atp8], f"{out}/ref_plus_atp8.gb", "genbank")
EOF

mito=$O/mito.fastq.gz
if [ ! -s "$mito" ]; then
  $mc bash -c 'set -o pipefail
    minimap2 -a -x map-ont --secondary=no -t 16 "$1" "$2" | samtools view -u -F 4 - | samtools fastq -' \
    _ "$O/ref.fasta" "$reads" 2> "$O/mito.log" | gzip > "$mito.tmp"
  mv "$mito.tmp" "$mito"
fi
len=$(grep -v '>' "$O/ref.fasta" | tr -d '\n' | wc -c)
bases=$(zcat "$mito" | awk 'NR%4==2{s+=length($0)} END{printf "%.0f", s}')
echo "mitochondrial reads: $bases bases, $((bases / len))x the reference"
# seqtk reads a "fraction" of 1 or more as a number of reads, so below 100x take them all
if [ "$bases" -gt $((100 * len)) ]; then
  seqtk sample -s 1 "$mito" "$(python3 -c "print(100*$len/$bases)")" | gzip > "$O/mito_100x.fastq.gz"
else
  cp "$mito" "$O/mito_100x.fastq.gz"
fi

if [ ! -s "$O/flye/assembly.fasta" ]; then
  flye --pacbio-hifi "$O/mito_100x.fastq.gz" --genome-size "$len" --out-dir "$O/flye" --threads 16 > "$O/flye.log" 2>&1
fi
cat "$O/flye/assembly_info.txt"

a=$O/annot
rm -rf "${O:?}/annot"; mkdir -p "$a"
(cd "$a" && PATH=${MITOFINDER_PY2_BIN:?}:$PATH python2 "${MITOFINDER:?}" -j e5 \
  -a "$O/flye/assembly.fasta" -r "$ref" -o "$code" -p 8 -t mitfi > mf.log 2>&1)
cp "$a/e5/e5_MitoFinder_mitfi_Final_Results/e5_mtDNA_contig.gb" "$O/input.gb"

for arm in noatp8 atp8; do
  r=$ref; [ "$arm" = atp8 ] && r=$O/ref_plus_atp8.gb
  rm -rf "${O:?}/runs/${arm}_apply"   # the audit log is appended to
  READS_TECH=hifi CR_FLANKS='[]' "$here/run_e1.sh" "$arm" "$O/input.gb" "$reads" "$r" "$code" apply "$O/runs" > /dev/null
  echo "$arm: done"
done
