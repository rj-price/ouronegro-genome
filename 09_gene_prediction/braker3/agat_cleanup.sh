#!/bin/bash
#SBATCH -p short
#SBATCH --mem=3G
#SBATCH --cpus-per-task=1

conda activate AGAT_env

basedir=/mnt/shared/scratch/awebb/private/
indir=${basedir}/masked_genomes
outdir=${basedir}/gene_annotation
logD=${basedir}/logs

# braker 3
for D in ${outdir}/combined_evidence/BRAKER3*
do
	cd $D
	# add start and stops
	id=$(basename $D | sed 's/BRAKER*._//g')
	agat_sp_add_start_and_stop.pl \
	--gff ${D}/braker.gff3 \
	-e \
	--fasta /mnt/shared/scratch/awebb/private/masked_genomes/${id}.softmasked.fasta.masked.fasta \
	-o ${D}/braker.stops.gff3 
	# filter those w.o. stops or starts
	ID=$(basename $D)
	agat_sp_filter_incomplete_gene_coding_models.pl \
	--gff ${D}/braker.stops.gff3 \
	--fasta /mnt/shared/scratch/awebb/private/masked_genomes/${id}.softmasked.fasta.masked.fasta \
	-o ${D}/braker.entire.gff3
	# mark premature stops
	agat_sp_flag_premature_stop_codons.pl \
	--gff ${D}/braker.entire.gff3 \
	--fasta /mnt/shared/scratch/awebb/private/masked_genomes/${id}.softmasked.fasta.masked.fasta \
	-o ${D}/braker.annot.gff3
	# throw them out
	agat_sp_filter_feature_by_attribute_presence.pl \
	--gff ${D}/braker.annot.gff3 \
	-a pseudo \
	-o ${D}/${ID}.agat.cleaned.gff3
done
cd ${outdir}

