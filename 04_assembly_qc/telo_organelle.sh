#!/bin/bash
#SBATCH -J on_telorg -p short -c 8 --mem=16G -t 6:00:00
#SBATCH -o /home/jnprice/scratch/private/ouronegro/assembly_trial/qc_full/telo_organelle_%j.log
# Telomeres (plant TTTAGGG) with rust-assembler-nf's telomere_scan.py; organelle BLASTn screen with its mito_screen.py.
set -euo pipefail
Q=/home/jnprice/scratch/private/ouronegro/assembly_trial/qc_full
A=/home/jnprice/scratch/private/ouronegro/assembly_trial/results_full/OuroNegro.hifiasm_l0/scaffolding/asm_hap1_scaffolds_final.fa.gz
BIN=/home/jnprice/pipelines/rust-assembler-nf/bin
B=/mnt/apps/users/jnprice/conda/envs/blast/bin
gunzip -c $A > $TMPDIR/asm.fa
python3 -I $BIN/telomere_scan.py $TMPDIR/asm.fa --assembly-id OuroNegro_full --motif TTTAGGG \
    --min-units 3 --interstitial-min-units 20 --end-window 10000 \
    --arrays $Q/telomeres/telomere_arrays.tsv --out $Q/telomeres/telomeres.json
conda run --no-capture-output -n ont_assembly tidk search -s TTTAGGG -w 100000 -o OuroNegro -d $Q/telomeres $TMPDIR/asm.fa
cd $Q/organelle
$B/makeblastdb -in Pvulgaris_organelles.fa -dbtype nucl -out organelle_db > makeblastdb.log
$B/blastn -query $TMPDIR/asm.fa -db organelle_db -dust yes -perc_identity 90 -num_threads 8 -max_target_seqs 50 \
    -outfmt '6 qseqid qlen qstart qend pident length sseqid' > organelle_hits.tsv
python3 -I $BIN/mito_screen.py --fasta $TMPDIR/asm.fa --hits organelle_hits.tsv --assembly-id OuroNegro_full \
    --out-fasta $TMPDIR/nuclear.fa --out-mito organelle_contigs.fa --out-tsv organelle_screen.tsv --out-json organelle_screen.json
