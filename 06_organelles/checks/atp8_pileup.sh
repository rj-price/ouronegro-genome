#!/bin/bash
#SBATCH -J atp8_pile -p short -c 2 --mem=8G -t 1:00:00
#SBATCH -o /mnt/shared/scratch/jnprice/private/ouronegro/organelles/logs/%x_%j.out
# Read support at the atp8 1 bp insertion site and across the mito circle junction.
set -euo pipefail
B=/mnt/apps/users/jnprice/conda/envs/bean_nlr/bin
cd /mnt/shared/scratch/jnprice/private/ouronegro/organelles/annot
$B/samtools view -b org_reads.bam OuroNegro_mt:306300-306360 > atp8.bam && $B/samtools index atp8.bam
$B/samtools mpileup -B -Q 0 -d 1000 -f org_rot.fa -r OuroNegro_mt:306325-306350 atp8.bam | awk '{n=gsub(/[+-][0-9]+/,"&",$5); print $1,$2,$3,$4,"indels",n}'
echo "reads spanning mito start (1-200), i.e. junction support:"
$B/samtools view -c -q 20 org_reads.bam OuroNegro_mt:1-200
