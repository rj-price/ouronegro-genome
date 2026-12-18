# Ouro Negro genome analysis scripts

Scripts used for the genome report "A chromosome-scale genome assembly of the disease-resistant common bean (*Phaseolus vulgaris* L.) cultivar 'Ouro Negro'".

The scripts cover read QC, assembly, curation, quality control, repeat, centromere and gene annotation, functional annotation, NLR identification, organelle genomes, figures and the GenBank submission files. 

## Data

| Data | Location |
|---|---|
| PacBio HiFi reads (2025 and 2026 Revio runs) | SRA SRR42102499, SRR42102498 (BioSample SAMN65867338) |
| Hi-C reads | SRA SRR42102497 (BioSample SAMN65867339) |
| Nuclear assembly and gene annotation | GenBank, BioProject PRJNA1570930, WGS [**TODO: WGS accession**] |
| Chloroplast and mitochondrial genomes | GenBank QB421234 and QB429363 |
| Gene models, proteins, CDS, InterProScan results, repeat library and annotation, centromere, satellite and telomere calls, CpG methylation | Zenodo (10.5281/zenodo.25233078) |

## Running environment

Everything ran on the Crop Diversity HPC (SLURM, Debian Linux). Shell scripts are SLURM batch scripts (`sbatch script.sh`). They contain the absolute paths of that cluster. To rerun them elsewhere, change the paths at the top of each script.

- **Raw read delivery.** `01_reads_kmers/bam2fq_2025.sh`, `02_assembly/prep_cram.sh` and `08_centromeres_rdna/run_meth.sh`
  read the sequencing delivery from `/path/to/sequencing_delivery/Pvulgaris_OuroNegro`. That is a placeholder for the
  delivery directory on the NIAB archive; the reads themselves are in SRA (accessions above).
- **Conda environments** are called with `conda run -n <env>` or by the full path to their `bin/` directory (`/mnt/apps/users/jnprice/conda/envs/<env>`). Environment names are given in the scripts; tool versions are listed below.
- **Containers.** Apptainer images were pulled by Nextflow from the nf-core/BioContainers and Seqera registries. Scripts that call an image directly name it by its cache file name, which encodes the registry path.
- **Nextflow** 26.04.6. `conf/gruffalo.config` is a copy of the site settings that `04_assembly_qc/v1_depth/depth.config` and `10_functional_annotation/ips6.config` include from the author's home directory. Both configs also include the nf-core `cropdiversityhpc` institutional profile from GitHub.
- **Scripts from another repository of ours.** `rust-assembler-nf/` holds `telomere_scan.py` and `mito_screen.py`, copied from our own pipeline rust-assembler-nf (MIT licence, https://doi.org/10.5281/zenodo.23881385; files as of commits f102ba6 and 587a628), with that pipeline's LICENSE beside them. The scripts in `03_curation` and `04_assembly_qc` call them from `/home/jnprice/pipelines/rust-assembler-nf/bin`.

## Layout

Folders follow the order of the Materials and methods.

### 01_reads_kmers: read statistics and genome profiling

| Script | What it does |
|---|---|
| `bam2fq_2025.sh` | Checks the MD5 of the 2025 HiFi BAM and converts it to FASTQ with `samtools fastq`. |
| `readstats.sh` | SeqKit `stats` and `fx2tab` (read length and mean quality per read). |
| `summarise.py` | Read summary table (Table 1) and length/quality plots (Fig. S1). |
| `kmer.sh` | Jellyfish 2.3.1 21-mer count and histogram of all HiFi reads; GenomeScope 2.0.1 with p = 1 and p = 2 (Fig. S2). |

### 02_assembly: assembly and scaffolding

| Script | What it does |
|---|---|
| `prep_cram.sh` | Converts the Hi-C FASTQ pair to CRAM, the input format of the pipeline. |
| `run_stol.sh` | Runs sanger-tol/genomeassembly 1.0.1 (hifiasm `-l0`, bwa-mem2, YaHS, BUSCO, MerquryFK) with `RUN=full`. |
| `site.config` | Cluster settings for the pipeline. |
| `inputs/genomic_full.yaml`, `inputs/spec_full.yaml` | Pipeline inputs: both HiFi runs pooled, Hi-C CRAM; one collapsed primary assembly, no purging or phasing. |

### 03_curation: manual curation

| Script | What it does |
|---|---|
| `curate.py` | Makes the curated assembly (v1) from the YaHS scaffolds: removes organelle scaffolds, renames and orients chromosomes, repairs the chromosome 4 end. Writes `curation_log.tsv`. |
| `validate.sh` | Statistics and telomere scan (TTTAGGG, at least 3 units, 10 kb end window) on v1. |
| `qc_v1.sh` | BUSCO and MerquryFK on v1 with the pipeline's containers, lineage and 31-mer table. |
| `investigate/investigate.sh`, `investigate/place.py` | Evidence for placing unplaced scaffolds: alignment to 'USDA Rattler' and Hi-C contacts. |
| `investigate2/run.sh` | HiFi reads spanning the chromosome 2 interstitial telomere array, and the orthologous region and small telomere-capped scaffolds in four reference assemblies. |

### 04_assembly_qc: assembly quality assessment

| Script | What it does |
|---|---|
| `fcs_gx.sh`, `fcs_adaptor.sh` | NCBI FCS-GX (taxid 3885) and FCS-adaptor 0.5.5 screens. |
| `telo_organelle.sh` | Telomere scan and tidk on the uncurated scaffolds, and the BLASTn organelle screen (`mito_screen.py`) that classes scaffolds as organellar. |
| `coverage.sh` | HiFi reads mapped to the uncurated scaffolds. |
| `v1_depth/nf-head.sh`, `v1_depth/depth.config` | HiFi reads aligned to v1 plus both organelle genomes with nf-core modules `minimap2/align`, `samtools/flagstat` and `mosdepth` (100 kb windows), through `nextflow module run`. Input for Fig. S4. |

### 05_reference_comparison

| Script | What it does |
|---|---|
| `align.sh` | Cuts the assembly into 1 Mb windows and aligns them to a reference with minimap2 `-x asm20 --secondary=no`. Arguments: query, output dir, reference FASTA, short name, axis label. |
| `summarise_paf.py` | Restores window offsets, keeps alignments with MAPQ ≥ 20 and length ≥ 10 kb, assigns each scaffold to a reference chromosome and draws a dot plot. |

References: 'USDA Rattler' GCA_059630485.1, BAT93 GCA_056869985.1, YP4 GCA_051622355.1 (NCBI Datasets) and G19833 v2.0 (Phytozome genome 442).

### 06_organelles: organelle genomes

| Script | What it does |
|---|---|
| `run_oatk.sh` | oatk 1.0 with OatkDB v20230921 embryophyte HMMs, minimum k-mer coverage 60, 100 and 150 (SLURM array). |
| `rotate.py` | Rotates each circle to the start and strand of its RefSeq counterpart. |
| `run_annot.sh` | Liftoff 1.6.3 (`-copies -sc 0.95`) of NC_009259.1 and NC_045135.1 annotations. |
| `fix_transspliced.py` | Places trans-spliced genes (*rps12*; *nad1*, *nad2*, *nad5*) through a minimap2 whole-genome alignment. |
| `check_cds.py` | Compares each CDS with the reference. |
| `checks/` | HiFi read support for the *atp8* homopolymer and the extra *atp9* copy (`check_reads.sh`, `atp8_pileup.sh`), and the search for *cox2* (`cox2_check.sh`, `cox2_check2.sh`, `cox2_region.py`). |

### 07_repeats: repeat annotation

| Script | What it does |
|---|---|
| `run_earlgrey.sh` | EarlGrey 6.3.1, `-r viridiplantae -c yes -m yes -d yes -e yes`. |

### 08_centromeres_rdna: centromeric satellites, methylation and rDNA

Run in this order:

| Script | What it does |
|---|---|
| `run_trf.sh` | Tandem Repeats Finder 4.10.0rc2 (2 7 7 80 10 50 2000) on each sequence. |
| `trf_to_tsv.py` | Converts the TRF output to `trf.tsv` and writes the consensus sequences of arrays ≥ 5 kb with a TRF period ≥ 90 bp (`cons.fa`) and the same sequences doubled (`cons2.fa`). Then `makeblastdb -in cons2.fa -dbtype nucl -out cons2`. |
| `run_satclust.sh`, `cluster_sats.py` | All-against-all BLASTn of consensuses against doubled consensuses; single-linkage clusters at ≥ 75% identity over ≥ 60% of the length → `sat_families.tsv`. |
| `probe_match.py` | Searches each consensus for the CentPv1, CentPv2 and khipu FISH probes (Iwata-Otsubo et al. 2016), both strands, all rotations, ≤ 3 mismatches. |
| `sat_positions.py` | Prints where the main families lie along each chromosome. |
| `cen_intervals.py` | Centromere candidate per chromosome: the largest CentPv1 (F1) or CentPv2 (F4) cluster, merging arrays within 500 kb. |
| `run_meth.sh` | Realigns all HiFi reads to v1 with minimap2, keeping MM/ML tags, and counts depth in 100 kb windows. Its modkit step failed on these tags and was not used. |
| `run_cpg.sh` | pb-CpG-tools 3.0.0 on primary alignments. |
| `plot_centromeres.py` | Per-chromosome evidence table (`centromere_summary.tsv`) and overview plot. |
| `run_barrnap.sh` | barrnap 0.9 `--kingdom euk` for 45S and 5S rDNA. |

### 09_gene_prediction

| Script | What it does |
|---|---|
| `run_abinitio.sh` | Helixer 0.3.7 (land_plant), Tiberius 2.0.7 (angiosperms), ANNEVO 2.3.3 (Magnoliopsida) and OrionGeno v2026.4.17 (plants) on the unmasked assembly. |
| `busco_abinitio.sh` | Protein BUSCO (fabales_odb12) for each ab initio set. |
| `nlr_overlap.py` | Counts NLR-Annotator loci covered (≥ 50%) by one gene of each gene set. |
| `braker3/run_hisat2.sh`, `braker3/hisat2_gruff.sh` | HISAT2 2.2.1 (`--dta`) alignment of the RNA-seq to the soft-masked assembly, sorted and indexed with samtools. |
| `braker3/run_braker3.sh`, `braker3/BRAKER3_ETP_gruff.sh` | BRAKER3 3.0.8 in a Singularity container, with the OrthoDB v11 proteins (`odb11v0_all.fasta`) and the `old_RNA` BAM. |
| `braker3/agat_cleanup.sh` | AGAT 1.4.1 clean-up of `braker.gff3`: add start and stop codons, drop incomplete models, flag and remove premature stops. |
| `merge/01_prep.sh`, `merge/to_evm.py` | AGAT 1.4.2 normalisation of BRAKER3 (longest isoform) and the four ab initio sets; reformat for EVidenceModeler. |
| `merge/02_evm.sh` | EVidenceModeler 2.1.0, 1 Mb segments with 100 kb overlap. Weights in `weights_<RUN>.txt`; the release set is `RUN=hx` (`weights_hx.txt`: BRAKER3 2, Helixer 2, Tiberius, ANNEVO and OrionGeno 1). `weights.txt` and `weights_eq.txt` are the other two sets in the sweep. |
| `merge/03_filter.sh`, `merge/rescue.py`, `merge/filter_models.py` | Adds back models predicted identically by ≥ 2 sources where EVM left no gene; Pfam 35 `hmmsearch --cut_ga`; removes transposon-derived models, fragments and models with introns < 10 bp; renames genes by position. |
| `merge/04_qc.sh` | Protein BUSCO and NLR locus coverage of the merged set. |
| `merge/run_all.sh` | Chains steps 02 to 04 as dependent SLURM jobs. |
| `checks/check_genes.py`, `checks/run_checks.sh` | Structure checks on the final gene set against the genome and protein FASTA (duplicate IDs, orphan parents, CDS length, start and stop codons, internal stops, exon/CDS consistency, genes over gaps, overlapping genes). |

### 10_functional_annotation

| Script | What it does |
|---|---|
| `prefetch_ips6_data.sh`, `prefetch_ips6_images.sh` | Download InterPro 111.0 data and the InterProScan 6 container images before the run. |
| `run_ips6.sh`, `ips6.config` | InterProScan 6.0.3.0 (ebi-pf-team/interproscan6) on the release proteins: 18 default analyses plus DeepTMHMM2 and TMbed on GPU, GO terms and pathways, no Matches API. |
| `ips_summary.py`, `ips_summary.sh` | Counts reported in the text (proteins with matches, InterPro entries, GO terms, pathways, transmembrane and signal peptide predictions). |

### 11_nlr

| Script | What it does |
|---|---|
| `run_nlr_annotator.sh` | NLR-Annotator v2.1b on the assembly. |
| `nlr_eval/run_miniprot.sh`, `nlr_eval/nlr_eval.py`, `nlr_eval/nlr_summary_plot.py` | Agreement of the four ab initio gene sets at NLR loci, with curated NLR proteins from other common bean genomes projected by miniprot as a reference. |
| `rgenes/valentini_markers.sh`, `rgenes/valentini_primers.fa` | Places the published primers of ten Pv04 markers (Valentini et al. 2017) on chromosome 4 of 'Ouro Negro' and G19833 v2.0 with BLASTn (blastn-short). |

### 12_figures

| Script | What it does |
|---|---|
| `run_figures.sh`, `hic_to_v1.py`, `make_figures.py` | Fig. 1 (Hi-C contact map moved from the YaHS scaffolds to v1 coordinates, 500 kb bins), Fig. 2 (chromosome overview) and Fig. 3 (dot plots). |
| `make_fig4.py` | Fig. 4, the disease resistance region on chromosome Pv04: the marker-defined *Co-3^4*/*Phg-3* and *Ur-14* intervals with NLR loci, genes and khipu satellite arrays, and the order of the Valentini et al. (2017) markers in 'Ouro Negro' against G19833 v2.0. |
| `make_figS2.py` | Fig. S2, the GenomeScope2 haploid (p = 1) and diploid (p = 2) linear plots side by side as panels a and b. |
| `run_figS3.sh` | Fig. S3, MerquryFK copy-number spectrum (x-axis cut at 200). |
| `make_figS4.py` | Fig. S4 and the read-depth numbers in the text. |

Fig. S1 comes from `01_reads_kmers/summarise.py`.

### 13_genbank_submission

| Script | What it does |
|---|---|
| `make_fsa.py` | Writes the genome FASTA with chromosome tags in the deflines. |
| `prepare_gff.py` | Adds GenBank locus tags (prefix ADCYRL) and flags the 121 partial gene models. |
| `run_table2asn_genome.sh` | Builds the annotated `.sqn` with table2asn (gaps of 100 N, linkage evidence proximity-ligation). |
| `gff_to_tbl.py`, `run_table2asn_organelles.sh` | Feature tables and `.sqn` files for the chloroplast and mitochondrion. |

## Software versions

| Step | Software |
|---|---|
| Reads, k-mers | SeqKit, SAMtools, Jellyfish 2.3.1, GenomeScope 2.0.1 |
| Assembly | sanger-tol/genomeassembly 1.0.1, Nextflow 26.04.6, hifiasm 0.25.0-r726, bwa-mem2 2.2.1, YaHS 1.2.2, PretextMap 0.2.4, Juicer tools 2.20.00, cooler 0.10.4 |
| Quality control | BUSCO 6.1.0 (fabales_odb12), MerquryFK 1.2, FastK 1.2, gfastats 1.3.11, FCS-GX (January 2023 database), FCS-adaptor 0.5.5, minimap2 2.30, SAMtools 1.25, mosdepth 0.3.14, tidk 0.2.65, BLAST+ |
| Organelles | oatk 1.0, Liftoff 1.6.3, minimap2 |
| Repeats and satellites | EarlGrey 6.3.1, Tandem Repeats Finder 4.10.0rc2, BLAST+, pb-CpG-tools 3.0.0, barrnap 0.9 |
| Genes | Helixer 0.3.7, Tiberius 2.0.7, ANNEVO 2.3.3, OrionGeno v2026.4.17, BRAKER3 3.0.8, HISAT2 2.2.1, SAMtools, AGAT 1.4.2, EVidenceModeler 2.1.0, gffread, HMMER 3.4 (Pfam 35) |
| Function | InterProScan 6.0.3.0, InterPro 111.0 |
| NLRs | NLR-Annotator v2.1b, miniprot, BLASTn 2.16.0 |
| Figures | Python 3, Matplotlib 3.10, pandas, NumPy, h5py |

## Known gaps

- **NLR evaluation.** `11_nlr/nlr_eval/nlr_eval.py` imports helper functions (`curation_phaseA.py`) from a separate, unpublished project, and its reference panel of curated NLR proteins (`panel_curated6.faa`) is unpublished data from A. Webb. Neither is in this repository, so this step cannot be rerun from here.
- **TRF table and consensus FASTA.** The step that turned the TRF output into `trf.tsv`, `cons.fa` and `cons2.fa` was run interactively and not saved. `08_centromeres_rdna/trf_to_tsv.py` was written on 15 Dec 2026 to replace it and reproduces all three files from the original TRF output. The `makeblastdb` call for `cons2` was not saved either; it is given above.
- **Checks without saved scripts.** Two checks reported in the text were run as one-off commands: the alignment showing that every removed organelle scaffold is ≥ 95% organellar (1.1 kb unaligned in total), and the count of HiFi reads spanning the junctions of the chromosome 11 plastid insertion (15 and 19 reads).

## Licence

MIT licence, in `LICENSE`. The files in `rust-assembler-nf/` keep that pipeline's own MIT licence, in
`rust-assembler-nf/LICENSE`.

## Citation

[**TODO: cite the paper**]

This repository is archived on Zenodo; cite the concept DOI [10.5281/zenodo.25379308](https://doi.org/10.5281/zenodo.25379308), which always resolves to the latest release.

Author and licence metadata for the archive are in `CITATION.cff` and `.zenodo.json`.

