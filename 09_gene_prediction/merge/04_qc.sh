#!/bin/bash
#SBATCH -J on_evm_qc -p short -c 32 --mem=48G -t 06:00:00
#SBATCH -o /mnt/shared/scratch/jnprice/private/ouronegro/annotation/merge/logs/%x_%j.out
# Protein BUSCO (fabales_odb12) on the merged set and on BRAKER3, then NLR locus coverage for every set.
set -euo pipefail
R=${RUN:+_$RUN}
ANN=/mnt/shared/scratch/jnprice/private/ouronegro/annotation
M=$ANN/merge
DB=/mnt/shared/scratch/jnprice/private/ouronegro/annotation/busco_db
BUSCO="apptainer exec -B /mnt/shared /mnt/apps/users/jnprice/apptainer_cache/community-cr-prod.seqera.io-docker-registry-v2-blobs-sha256-96-963bad66c10646cf0adb1967cc462ad04d02789ddbfae4fbb94182291dbddf8c-data.img busco"
GFFREAD=/mnt/apps/users/jnprice/conda/envs/evm/bin/gffread
mkdir -p $M/qc$R && cd $M/qc$R
$BUSCO -i $M/final$R/OuroNegro_v1.proteins.fa -m proteins -l fabales_odb12 --download_path $DB --offline -c 32 -o merged --out_path . -f --opt-out-run-stats
grep -H "C:" */short_summary*.txt $M/qc/braker3/short_summary*.txt | tee busco_summary.txt
cd $ANN && python3 busco_prot/nlr_overlap.py braker3=$M/prep/BRAKER3.agat.gff3 evm_unfiltered=$M/evm$R/OuroNegro.EVM.gff3 merged=$M/final$R/OuroNegro_v1.genes.gff3 | tee $M/qc$R/nlr_overlap.txt
