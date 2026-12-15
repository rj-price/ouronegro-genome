#!/usr/bin/env bash
#SBATCH -J on_depth_head
#SBATCH --partition=long
#SBATCH --mem=6G
#SBATCH --cpus-per-task=2
#SBATCH --time=7-00:00:00
#SBATCH --output=logs/nf_head_%j
# Rung 2 (nf-core modules): realign all HiFi reads to v1 + chloroplast + mitochondrion so organelle reads
# map to the organelle genomes instead of piling onto nuclear insertions; then flagstat and depth in 100 kb windows.
# Submit from assembly_trial/qc_v1_depth/:  sbatch scripts/nf-head.sh
set -euo pipefail
export NXF_OPTS='-Xms1g -Xmx4g'
P=/mnt/shared/scratch/jnprice/private/ouronegro
D=$P/assembly_trial/qc_v1_depth
REF=$D/ref/OuroNegro_v1_plus_organelles.fa
NF="conda run --no-capture-output -n nextflow nextflow"
CFG="-c $D/scripts/depth.config"

# One query file: two FASTQs passed to minimap2 would be read as a pair.
[ -s $D/ref/hifi_pooled.fastq.gz ] || cat $P/raw_2025_full/m84105_251006_115952_s1.hifi.fastq.gz $P/raw_2026/SDahale_S1.fastq.gz > $D/ref/hifi_pooled.fastq.gz

$NF module run nf-core/minimap2/align $CFG -resume \
    --meta.id OuroNegro_v1_org --reads $D/ref/hifi_pooled.fastq.gz \
    --meta2.id v1_org --reference $REF \
    --bam_format true --bam_index_extension bai --cigar_paf_format false --cigar_bam false \
    --outdir $D/results/minimap2
BAM=$D/results/minimap2/OuroNegro_v1_org.bam
$NF module run nf-core/samtools/flagstat $CFG -resume \
    --meta.id OuroNegro_v1_org --bam $BAM --bai $BAM.bai --outdir $D/results/flagstat
$NF module run nf-core/mosdepth $CFG -resume \
    --meta.id OuroNegro_v1_org --bam $BAM --bai $BAM.bai --bed $D/ref/win100k.bed \
    --meta2.id v1_org --fasta $REF --quantize_labels '[]' --outdir $D/results/mosdepth
