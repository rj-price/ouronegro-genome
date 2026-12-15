#!/bin/bash
#SBATCH -J on_evm_prep -p short -c 4 --mem=24G -t 06:00:00
#SBATCH -o /mnt/shared/scratch/jnprice/private/ouronegro/annotation/merge/logs/%x_%j.out
# Normalise BRAKER3 (Anne Webb, longest isoform per gene) and the four ab initio sets with AGAT, then reformat for EVM.
set -euo pipefail
cd /mnt/shared/scratch/jnprice/private/ouronegro/annotation/merge
A=/mnt/shared/scratch/jnprice/private/ouronegro/annotation/abinitio
B=/mnt/shared/scratch/awebb/HB_reads/OuroNegro_new/BRAKER3_OuroNegro.agat.cleaned.gff3
mkdir -p prep && cd prep
AG="conda run --no-capture-output -n agat"
declare -A IN=( [BRAKER3]=$B [Helixer]=$A/helixer/OuroNegro_helixer.gff3 [Tiberius]=$A/tiberius/OuroNegro_tiberius.gff3
               [ANNEVO]=$A/annevo/OuroNegro_annevo.gff3 [OrionGeno]=$A/oriongeno/OuroNegro_oriongeno.gtf )
for t in "${!IN[@]}"; do
  rm -f $t.agat.gff3 $t.longest.gff3
  $AG agat_convert_sp_gxf2gxf.pl -g ${IN[$t]} -o $t.agat.gff3 > $t.agat.log 2>&1
  if [ $t = BRAKER3 ]; then
    $AG agat_sp_keep_longest_isoform.pl -gff $t.agat.gff3 -o $t.longest.gff3 > $t.longest.log 2>&1
    mv $t.longest.gff3 $t.agat.gff3
  fi
  python3 ../to_evm.py $t $t.agat.gff3 > $t.evm.gff3
  echo "$t genes: $(awk '$3=="gene"' $t.evm.gff3 | wc -l)  mRNA: $(awk '$3=="mRNA"' $t.evm.gff3 | wc -l)"
done
cat BRAKER3.evm.gff3 Helixer.evm.gff3 Tiberius.evm.gff3 ANNEVO.evm.gff3 OrionGeno.evm.gff3 > ../gene_predictions.gff3
EVMU=$(conda run -n evm bash -c 'echo $CONDA_PREFIX')/opt/evidencemodeler-2.1.0/EvmUtils
$EVMU/gff3_gene_prediction_file_validator.pl ../gene_predictions.gff3 > validator.log 2>&1 || true
tail -5 validator.log
