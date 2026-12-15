#!/bin/bash
# Chain the merge stages (RUN=<name> uses weights_<name>.txt and suffixed output dirs); 01_prep.sh is submitted separately or pass its job id as $1.
cd /mnt/shared/scratch/jnprice/private/ouronegro/annotation/merge
DEP=${1:+--dependency=afterok:$1}
j2=$(sbatch --parsable --export=ALL $DEP 02_evm.sh)
j3=$(sbatch --parsable --export=ALL --dependency=afterok:$j2 03_filter.sh)
j4=$(sbatch --parsable --export=ALL --dependency=afterok:$j3 04_qc.sh)
echo "evm $j2  filter $j3  qc $j4"
