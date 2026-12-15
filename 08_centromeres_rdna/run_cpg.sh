#!/bin/bash
#SBATCH -J on_cpg -p medium -c 32 --mem=64G -t 12:00:00
#SBATCH -o /home/jnprice/scratch/private/ouronegro/annotation/centromeres/logs/%x_%j.out
# CpG 5mC site scores from the HiFi reads realigned to v1 (pb-CpG-tools; modkit 0.6.4 rejected these Revio MM/ML tags).
set -euo pipefail
O=/home/jnprice/scratch/private/ouronegro/annotation/centromeres/meth
E=/mnt/apps/users/jnprice/conda/envs/ont_assembly/bin
# Primary alignments only: minimap2 hard-clips supplementary records, which breaks their MM/ML offsets.
$E/samtools view -@ 16 -b -F 0x904 -o $TMPDIR/prim.bam $O/OuroNegro_hifi_v1.bam && $E/samtools index -@ 16 $TMPDIR/prim.bam
conda run --no-capture-output -n pbcpg aligned_bam_to_cpg_scores --bam $TMPDIR/prim.bam \
  --ref /home/jnprice/scratch/private/ouronegro/annotation/genome/OuroNegro_v1.fa \
  --output-prefix $O/OuroNegro_v1_cpg --threads 32
