#!/bin/bash
#SBATCH -J on_meth -p long -c 32 --mem=96G -t 2-00:00:00
#SBATCH -o /home/jnprice/scratch/private/ouronegro/annotation/centromeres/logs/%x_%j.out
# Realign all HiFi reads to v1 keeping the MM/ML 5mC tags; CpG methylation pileup with modkit; depth in 100 kb windows.
set -euo pipefail
T=/home/jnprice/scratch/private/ouronegro
G=$T/annotation/genome/OuroNegro_v1.fa
O=$T/annotation/centromeres/meth
R=/path/to/sequencing_delivery/Pvulgaris_OuroNegro
E=/mnt/apps/users/jnprice/conda/envs/ont_assembly/bin
( $E/samtools fastq -@ 4 -T MM,ML $R/Pvulgaris_OuroNegro_HiFi_20251013/m84105_251006_115952_s1_exported.bam
  $E/samtools fastq -@ 4 -T MM,ML $R/Pvulgaris_OuroNegro_HiFi_20261021/SDahale_S1_exported.bam ) \
  | $E/minimap2 -ax map-hifi -y --secondary=no -t 26 $G - \
  | $E/samtools sort -@ 4 -m 4G -T $TMPDIR/srt -o $O/OuroNegro_hifi_v1.bam
$E/samtools index -@ 8 $O/OuroNegro_hifi_v1.bam
conda run --no-capture-output -n modkit modkit pileup -t 32 --modified-bases 5mC --cpg --ref $G --combine-strands \
  $O/OuroNegro_hifi_v1.bam $O/OuroNegro_v1_CpG.bed --log-filepath $O/modkit.log
awk -v W=100000 'BEGIN{OFS="\t"}{for(s=0;s<$2;s+=W){e=s+W; if(e>$2)e=$2; print $1,s,e}}' $G.fai > $TMPDIR/win.bed
$E/samtools bedcov -c $TMPDIR/win.bed $O/OuroNegro_hifi_v1.bam > $O/win100k_all.tsv
$E/samtools bedcov -Q 1 -c $TMPDIR/win.bed $O/OuroNegro_hifi_v1.bam > $O/win100k_q1.tsv
