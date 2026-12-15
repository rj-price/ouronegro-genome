#!/bin/bash
#SBATCH -J on_cov -p long -c 32 --mem=96G -t 2-00:00:00
#SBATCH -o /home/jnprice/scratch/private/ouronegro/assembly_trial/qc_full/coverage/coverage_%j.log
# Map all HiFi reads back to the scaffolds; depth per scaffold and in 100 kb windows.
set -euo pipefail
T=/home/jnprice/scratch/private/ouronegro
A=$T/assembly_trial/results_full/OuroNegro.hifiasm_l0/scaffolding/asm_hap1_scaffolds_final.fa.gz
O=$T/assembly_trial/qc_full/coverage
E=/mnt/apps/users/jnprice/conda/envs/ont_assembly/bin
gunzip -c $A > $TMPDIR/asm.fa && $E/samtools faidx $TMPDIR/asm.fa
$E/minimap2 -ax map-hifi -t 28 $TMPDIR/asm.fa $T/raw_2025_full/m84105_251006_115952_s1.hifi.fastq.gz $T/raw_2026/SDahale_S1.fastq.gz \
  | $E/samtools sort -@ 4 -m 4G -T $TMPDIR/srt -o $O/OuroNegro_hifi_vs_hap1.bam
$E/samtools index -@ 8 $O/OuroNegro_hifi_vs_hap1.bam
$E/samtools coverage $O/OuroNegro_hifi_vs_hap1.bam > $O/per_scaffold.tsv
awk -v W=100000 'BEGIN{OFS="\t"}{for(s=0;s<$2;s+=W){e=s+W; if(e>$2)e=$2; print $1,s,e}}' $TMPDIR/asm.fa.fai > $TMPDIR/win.bed
# bedcov sums depth over each window; divide by width for mean depth. -Q1 drops MAPQ-0 (multi-mapping) reads.
$E/samtools bedcov -c $TMPDIR/win.bed $O/OuroNegro_hifi_vs_hap1.bam > $O/win100k_all.tsv
$E/samtools bedcov -Q 1 -c $TMPDIR/win.bed $O/OuroNegro_hifi_vs_hap1.bam > $O/win100k_q1.tsv
$E/samtools flagstat -@ 8 $O/OuroNegro_hifi_vs_hap1.bam > $O/flagstat.txt
