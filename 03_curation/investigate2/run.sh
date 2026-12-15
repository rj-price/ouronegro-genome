#!/bin/bash
#SBATCH -J on_inv2 -p short -c 8 --mem=48G -t 3:00:00
#SBATCH -o /home/jnprice/scratch/private/ouronegro/assembly_trial/curation/investigate2/run_%j.log
# 1) HiFi reads spanning the Chr02 interstitial telomere array (scaffold_7:26203551-26203740 in the uncurated assembly)
# 2) Is the array present at the orthologous position in the four references?
# 3) Where do the small telomere-capped scaffolds land in each reference?
set -euo pipefail
D=/mnt/shared/scratch/jnprice/private/ouronegro/assembly_trial
cd $D/curation/investigate2
B=/mnt/apps/users/jnprice/conda/envs/ont_assembly/bin
BAM=$D/qc_full/coverage/OuroNegro_hifi_vs_hap1.bam
ASM=$D/curation/investigate/asm.fa
# reads covering the array: all, MAPQ>=20, and those spanning it with >=2 kb flank each side
$B/samtools view -q 20 $BAM scaffold_7:26203551-26203740 | awk '{print $4, $4+length($10)}' > reads_q20.txt || true
$B/samtools view $BAM scaffold_7:26203551-26203740 | awk '$5<20' | wc -l > reads_lowmapq.txt
$B/samtools view -b -q 20 $BAM scaffold_7:26193551-26213740 > chr02_ITS_reads.bam; $B/samtools index chr02_ITS_reads.bam
$B/samtools faidx $ASM scaffold_7:26193551-26213740 > its_flank20k.fa
$B/samtools faidx $ASM scaffold_24 scaffold_27 scaffold_82 scaffold_93 scaffold_143 > small.fa
for R in Rattler BAT93-TE YP4 G19833; do
  F=$D/ref_compare/refs/$R.fa; [ $R = G19833 ] && F=/mnt/shared/scratch/awebb/HB_reads/G19833_contiguous/Pvulgaris_442_v2.0.softmasked.fa
  $B/minimap2 -t 8 -x asm20 --secondary=no $F its_flank20k.fa small.fa > vs_$R.paf
  # orthologous ITS window: target span of the flank alignment, scanned for TTTAGGG/CCCTAAA runs
  awk '$1~/^scaffold_7/ && $11>=5000 && $12>=20{print $6"\t"$8"\t"$9}' vs_$R.paf | sort -k2,2n | head -1 > its_$R.bed || true
  if [ -s its_$R.bed ]; then $B/samtools faidx $F $(awk '{print $1":"$2"-"$3}' its_$R.bed) > its_$R.fa; fi
done
