#!/bin/bash
#SBATCH -p medium -c 16 --mem=48G -t 12:00:00
#SBATCH -o /home/jnprice/scratch/private/ouronegro/logs/%x_%j.out
# usage: sbatch -J kmer_<set> kmer.sh <outdir> <fastq> [fastq...]
# Inputs must be complete FASTQ: jellyfish stops silently at a truncated record.
set -euo pipefail
OUT=$1; shift
E="conda run --no-capture-output -n jellyfish"
cd $TMPDIR
# jellyfish cannot read gzip itself: feed every input through a generator (zcat for .gz, cat otherwise)
for f in "$@"; do [[ $f == *.gz ]] && echo "zcat $f" || echo "cat $f"; done > generators
$E jellyfish count -C -m 21 -s 3G -t $SLURM_CPUS_PER_TASK -g generators -G 2 -o k21.jf
$E jellyfish histo -t $SLURM_CPUS_PER_TASK k21.jf > $OUT/k21.histo
# Inbred line: main peak is homozygous, so give an initial kcov from the peak (excluding error k-mers)
PEAK=$(awk '$1>=5 && $2>m {m=$2; p=$1} END{print p}' $OUT/k21.histo)
for P in 1 2; do
  $E genomescope2 -i $OUT/k21.histo -o $OUT/genomescope2_p$P -k 21 -p $P -n OuroNegro -l $(( P==2 ? PEAK/2 : PEAK ))
done
