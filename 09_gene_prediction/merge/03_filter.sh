#!/bin/bash
#SBATCH -J on_evm_filter -p medium -c 32 --mem=48G -t 24:00:00
#SBATCH -o /mnt/shared/scratch/jnprice/private/ouronegro/annotation/merge/logs/%x_%j.out
# Rescue consensus models EVM skipped (rescue.py), then Pfam 35 (hmmsearch --cut_ga) on the proteins, filter TE-derived and fragment models, rename, clean with AGAT.
set -euo pipefail
R=${RUN:+_$RUN}
M=/mnt/shared/scratch/jnprice/private/ouronegro/annotation/merge
ANN=/mnt/shared/scratch/jnprice/private/ouronegro/annotation
G=$ANN/genome/OuroNegro_v1.fa
TE=$ANN/earlgrey_v2/OuroNegro_EarlGrey/OuroNegro_summaryFiles/OuroNegro.filteredRepeats.bed
PFAM=/mnt/shared/datasets/databases/pfam-35/Pfam-A.hmm
GFFREAD=/mnt/apps/users/jnprice/conda/envs/evm/bin/gffread
cd $M && mkdir -p filter$R final$R && cd filter$R
python3 $M/rescue.py $M/evm$R/OuroNegro.EVM.gff3 evm.rescued.gff3 $(for s in BRAKER3 Helixer Tiberius ANNEVO OrionGeno; do printf '%s=%s ' $s $M/prep/$s.evm.gff3; done) | tee rescue_summary.txt
$GFFREAD evm.rescued.gff3 -g $G -y evm.prot.fa -x evm.cds.fa
# split proteins into 16 chunks and run hmmsearch in parallel (2 threads each)
awk -v n=16 '/^>/{f=sprintf("chunk_%02d.fa", c++ % n)} {print > f}' evm.prot.fa
ls chunk_*.fa | xargs -P 16 -I{} conda run -n oatk hmmsearch --cut_ga --cpu 2 --noali -o /dev/null --domtblout {}.domtbl $PFAM {}
cat chunk_*.fa.domtbl > evm.pfam.domtbl && rm chunk_*
python3 $M/filter_models.py evm.rescued.gff3 evm.prot.fa evm.pfam.domtbl $TE $G.fai filtered evm.cds.fa | tee filter_summary.txt
cd $M/final$R
rm -f OuroNegro_v1.genes.gff3
conda run --no-capture-output -n agat agat_convert_sp_gxf2gxf.pl -g ../filter$R/filtered.gff3 -o OuroNegro_v1.genes.gff3 > agat.log 2>&1
$GFFREAD OuroNegro_v1.genes.gff3 -g $G -y OuroNegro_v1.proteins.raw.fa -x OuroNegro_v1.cds.fa
sed '/^>/!s/\.//g' OuroNegro_v1.proteins.raw.fa > OuroNegro_v1.proteins.fa && rm OuroNegro_v1.proteins.raw.fa
echo "final genes: $(awk '$3=="gene"' OuroNegro_v1.genes.gff3 | wc -l)"
