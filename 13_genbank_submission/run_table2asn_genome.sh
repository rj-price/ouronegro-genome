#!/bin/bash
#SBATCH -J on_table2asn -p short -c 2 --mem=16G -t 06:00:00
#SBATCH -o /mnt/shared/scratch/jnprice/private/ouronegro/ncbi_uploads/logs/%x_%j.out
# Build the annotated .sqn for the Genome Submission Portal.
# Needs: template.sbt from
# https://submit.ncbi.nlm.nih.gov/genbank/template/submission/ saved in this folder,
# the merged gene set (annotation/merge/final_hx/, weights BRAKER3 2, Helixer 2, others 1), and 04_genome/OuroNegro_v1.fsa (nuclear only).
# Set TEST=1 to run without template.sbt for a validation dry run.
set -euo pipefail
PREFIX=${PREFIX:-ADCYRL}   # locus tag prefix registered with BioProject PRJNA1570930
U=/mnt/shared/scratch/jnprice/private/ouronegro/ncbi_uploads
cd $U/05_annotation
T="-t template.sbt"; if [ -n "${TEST:-}" ]; then T=; elif [ ! -f template.sbt ]; then echo "template.sbt missing"; exit 1; fi
python3 prepare_gff.py $U/../annotation/merge/final_hx/OuroNegro_v1.genes.gff3 $U/04_genome/OuroNegro_v1.fsa $PREFIX ${PRODUCTS:-} > OuroNegro_v1.gff
cp $U/04_genome/OuroNegro_v1.fsa .
conda run --no-capture-output -n table2asn table2asn -M n -J -c w -euk $T \
  -gaps-min 10 -gaps-unknown 100 -l proximity-ligation \
  -i OuroNegro_v1.fsa -f OuroNegro_v1.gff -o OuroNegro_v1.sqn \
  -w $U/04_genome/OuroNegro_v1.cmt -V b -Z
rm OuroNegro_v1.fsa
cat OuroNegro_v1.stats 2>/dev/null | head -40
echo "Validator messages:"; grep -o -E '^[A-Za-z]+: valid \[[A-Za-z_.]+\]' OuroNegro_v1.val | sort | uniq -c
