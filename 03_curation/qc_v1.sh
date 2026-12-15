#!/bin/bash
#SBATCH -J on_qcv1 -p medium -c 16 --mem=64G -t 12:00:00
#SBATCH -o /home/jnprice/scratch/private/ouronegro/assembly_trial/curation/v1/qc/qc_v1_%j.log
# BUSCO + MerquryFK on curated v1, with the pipeline's containers, lineage and k31 FastK table so numbers compare with results_full.
set -euo pipefail
D=/mnt/shared/scratch/jnprice/private/ouronegro/assembly_trial
C=/mnt/apps/users/jnprice/apptainer_cache
KT=/mnt/shared/scratch/jnprice/nextflow-work/ouronegro_stol_full/d1/376629554a04da7be6caf5879ac74a
O=$D/curation/v1/qc; cd $O
cp $D/curation/v1/OuroNegro_v1.fa .
apptainer exec -B /mnt/shared $C/community-cr-prod.seqera.io-docker-registry-v2-blobs-sha256-56-56641ad3d1130e668134edc752fdf0bed1cc31da3b3d74730aa6edf40527493a-data.img \
    MerquryFK -v -T$SLURM_CPUS_PER_TASK $KT/OuroNegro.pacbio_hifi.k31.ktab OuroNegro_v1.fa merqury_v1
apptainer exec -B /mnt/shared $C/community-cr-prod.seqera.io-docker-registry-v2-blobs-sha256-96-963bad66c10646cf0adb1967cc462ad04d02789ddbfae4fbb94182291dbddf8c-data.img \
    busco --cpu $SLURM_CPUS_PER_TASK --in OuroNegro_v1.fa --out busco_v1 --mode genome --lineage_dataset fabales_odb12 \
    --download_path $D/busco_db --offline --opt-out-run-stats
rm OuroNegro_v1.fa
