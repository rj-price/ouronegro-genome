#!/bin/bash
#SBATCH -J on_curinv -p short -c 8 --mem=32G -t 2:00:00
#SBATCH -o /home/jnprice/scratch/private/ouronegro/assembly_trial/curation/investigate/investigate_%j.log
# Evidence for placing unplaced scaffolds: alignment to Rattler + Hi-C contacts (64 kb all-v-all; 16 kb within scaffold_6)
set -euo pipefail
cd /mnt/shared/scratch/jnprice/private/ouronegro/assembly_trial/curation/investigate
conda run -n ont_assembly minimap2 -t 8 -x asm20 --secondary=no ../../ref_compare/refs/Rattler.fa unplaced.fa > unplaced_vs_rattler.paf 2> mm.err
C=/mnt/apps/users/jnprice/apptainer_cache/depot.galaxyproject.org-singularity-cooler-0.10.4--pyhdfd78af_0.img
M=/mnt/shared/scratch/jnprice/private/ouronegro/assembly_trial/results_full/OuroNegro.hifiasm_l0/scaffolding/contact_maps/asm_hap1.mcool
apptainer exec -B /mnt/shared $C cooler dump --join -t pixels $M::/resolutions/64000 | gzip > pixels_64k.tsv.gz
apptainer exec -B /mnt/shared $C cooler dump --join -t pixels -r scaffold_6 $M::/resolutions/16000 > s6_16k.tsv
