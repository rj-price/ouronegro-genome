########## HISAT2 ouroNegro

conda activate HISAT2_env
basedir=/mnt/shared/scratch/awebb/private/

outdir=${basedir}/RNA_alignments
logD=${basedir}/logs
prefix=old_RNA

# index genome
hisat2-build \
-p 12 \
${outdir}/OuroNegro.softmasked.fasta \
OuroNegro.softmasked.fasta

# run hisat2
for file in ${outdir}/OuroNegro.softmasked.fasta
do
	id=$(basename $file .fasta)
	n=hs2_${id}.${prefix}
	sbatch --job-name=$n --error=${logD}/$n.err --output=${logD}/$n.out ~/hisat2_gruff.sh \
	${outdir}/${id}.fasta \
	/mnt/shared/scratch/awebb/private/RNA/P_vulgaris_PE_R1s_RNAs.fq.gz \
	/mnt/shared/scratch/awebb/private/RNA/P_vulgaris_PE_R2s_RNAs.fq.gz \
	${id}_${prefix} \
	${outdir}
done
