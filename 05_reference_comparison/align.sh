#!/bin/bash
#SBATCH -p short -c 8 --mem=32G -t 4:00:00 -J on_g19833
#SBATCH -o /home/jnprice/scratch/private/ouronegro/assembly_trial/ref_compare/align_%j.out
set -euo pipefail
D=/home/jnprice/scratch/private/ouronegro/assembly_trial/ref_compare
REF=/mnt/shared/scratch/awebb/HB_reads/G19833_contiguous/Pvulgaris_442_v2.0.softmasked.fa
# Optional args: query scaffolds, output dir, reference FASTA, reference short name, axis label
# (defaults: 26x trial assembly, this dir, G19833).
Q=${1:-/home/jnprice/scratch/private/ouronegro/assembly_trial/results/OuroNegro.hifiasm_l0/scaffolding/asm_hap1_scaffolds_final.fa.gz}
O=${2:-$D}
REF=${3:-$REF}
NAME=${4:-G19833}
LABEL=${5:-G19833 v2.0 (Andean)}
mkdir -p "$O"
SEQKIT=/mnt/apps/users/jnprice/conda/envs/illumina_assembly/bin/seqkit
# Whole-chromosome minimap2 runs OOM (48 GB with -c, 64 GB without) on these repeat-rich
# chromosomes, so align 1 Mb query windows; window offsets are restored in summarise_paf.py.
$SEQKIT fx2tab -n -i -l "$Q" > $O/scaffold_lengths.tsv
$SEQKIT sliding -W 1000000 -s 1000000 -g "$Q" > $TMPDIR/windows.fa
# asm20: Ouro Negro (Mesoamerican) vs G19833 (Andean) diverge by more than asm5/asm10 tolerate
conda run --no-capture-output -n ont_assembly minimap2 -x asm20 -t $SLURM_CPUS_PER_TASK --secondary=no "$REF" $TMPDIR/windows.fa > $O/ON_vs_$NAME.paf
conda run --no-capture-output -n data_science python -I $D/summarise_paf.py $O/ON_vs_$NAME.paf $O "$NAME" "$LABEL"
