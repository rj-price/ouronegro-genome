#!/bin/bash
#SBATCH -J on_figs -p short -c 2 --mem=24G -t 02:00:00
#SBATCH -o /mnt/shared/scratch/jnprice/private/ouronegro/manuscript/figures/logs/figs_%j.out
# Fig. 2 contacts first (needs h5py: env earlgrey), then the figures (env data_science).
# usage: sbatch run_figures.sh [fig1 fig2 fig3]
set -euo pipefail
F=/mnt/shared/scratch/jnprice/private/ouronegro/manuscript/figures
MCOOL=/mnt/shared/scratch/jnprice/private/ouronegro/assembly_trial/results_full/OuroNegro.hifiasm_l0/scaffolding/contact_maps/asm_hap1.mcool
if [ ! -s $F/out/hic_v1_500kb.npz ]; then
  conda run --no-capture-output -n earlgrey python -I $F/hic_to_v1.py $MCOOL 500000 $F/out/hic_v1_500kb.npz
fi
conda run --no-capture-output -n data_science python -I $F/make_figures.py $F/out "$@"
