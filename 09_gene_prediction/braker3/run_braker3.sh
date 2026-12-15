
# run braker3:
basedir=/mnt/shared/scratch/awebb/private/
indir=${basedir}/masked_genomes
outdir=${basedir}/gene_annotation
logD=${basedir}/logs

# BRAKER3
for file in ${indir}/OuroNegro.softmasked.fasta
do
	id=$(basename $file .softmasked.fasta.masked.fasta)
	n=B3_${id}
	sbatch --job-name=$n --error=${logD}/$n.err --output=${logD}/$n.out ~/BRAKER3_ETP_gruff.sh \
	$file \
	${id}_B3 \
	${basedir}/protein_references/odb11v0_all.fasta \
	${basedir}/RNA_alignments/OuroNegro.softmasked_old_RNA.sorted.bam \
	${outdir}/BRAKER3_${id}
done
