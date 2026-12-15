#!/bin/bash
#SBATCH -J org_reads -p short -c 16 --mem=24G -t 4:00:00
#SBATCH -o /mnt/shared/scratch/jnprice/private/ouronegro/organelles/logs/%x_%j.out
# Map the 2026 HiFi reads to the rotated organelles (plus the nuclear genome as decoy) and check two mito sites.
set -euo pipefail
O=/mnt/shared/scratch/jnprice/private/ouronegro/organelles; B=/mnt/apps/users/jnprice/conda/envs/bean_nlr/bin
cd $O/annot
cat OuroNegro_cp.fa OuroNegro_mt.fa > org_rot.fa
$B/minimap2 -ax map-hifi -t 14 --secondary=no org_rot.fa $O/../raw_2026/SDahale_S1.fastq.gz 2>/dev/null \
  | $B/samtools view -b -F 4 -q 1 - | $B/samtools sort -@4 -o org_reads.bam - && $B/samtools index org_reads.bam
$B/samtools coverage org_reads.bam
echo "reads spanning atp9 extra copy region (395400-395789) fully, and junction 395789->1:"
$B/samtools view -c -q 20 org_reads.bam OuroNegro_mt:395450-395760
$B/samtools depth -a -r OuroNegro_mt:395300-395789 org_reads.bam | awk '{s+=$3;n++} END{print "mean depth tail", s/n}'
$B/samtools depth -a -r OuroNegro_mt:200000-200500 org_reads.bam | awk '{s+=$3;n++} END{print "mean depth control", s/n}'
echo "atp8 site pileup:"
$B/samtools mpileup -f org_rot.fa -r OuroNegro_mt:306800-306820 org_reads.bam 2>/dev/null | cut -f1-4,5 | cut -c1-150
