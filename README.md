# *Ardea insignis* phylogenomics and population genomics workflow

This repository is organized around the master workflow script [shell/main.sh](shell/main.sh). The README documents the purpose of that script and the order in which it drives the analysis.

## Purpose

The `main.sh` pipeline runs the full *Ardea insignis* phylogenomics and population genomics workflow from raw ONT and Illumina inputs to downstream assembly, scaffolding, phylogenomics, and population-genomic analyses.

It is the canonical entry point for the project. All other files in `shell/` and `scripts/` are subordinate helpers that are called by this workflow or by the sub-jobs it submits.

## Workflow overview

The pipeline is divided into six parts.

### Part A — Raw data processing

1. Basecalling on the GPU node with Dorado
2. Transfer of the called BAM and summary TSV to the analysis server
3. NanoPlot QC on ONT reads
4. BAM-to-FASTQ conversion
5. ECMSD taxonomic screening of ONT reads before assembly

### Part B — Genome assembly and scaffolding

6. De novo assembly with AutDeNovo
7. Download chromosome-scale reference genomes for scaffolding
8. Trim Illumina reads with fastp
9. Polish the ONT assembly with Racon using Illumina reads
10. Run RagTag-based scaffolding and synteny plotting

### Part C — Comparative genomics and phylogenomics

11. Download Ardeidae mitogenomes and outgroup data
12. Download Ardeidae reference genomes and run BUSCO
13. Extract the *A. insignis* mitogenome with MitoFinder
14. Extract mitogenomes from all reference species with MitoFinder
15. Build the whole-mitogenome phylogeny
16. Build the partitioned mitogenome phylogeny
17. Re-run BUSCO with MetaEuk for nucleotide output
18. Build the BUSCO nucleotide phylogeny

### Part D — Population genomics

19. Map Illumina reads for the two *A. insignis* individuals
20. Run PSMC demographic analysis
21. Run ROH analysis

### Part E — Comparative PSMC for outgroup samples

22. Download outgroup Illumina reads
23. Trim outgroup reads with fastp
24. Run ECMSD on outgroup reads
25. Map outgroup reads to the *A. insignis* scaffolded reference
26. Run outgroup PSMC analysis
27. Run outgroup ROH analysis
28. Generate the 100 kb heterozygosity density plot

### Part F — Reporting

29. Convert the project README into a PDF report with Pandoc

## Files used by the master workflow

The live workflow depends on the following active entry points and helper files:

- `shell/main.sh` — master orchestration script
- `shell/nanoplot.sh` — ONT read QC
- `shell/bam2fastq.sh` — BAM to FASTQ conversion
- `shell/ecmsd.sh` — ONT contamination screening
- `shell/download_refgenomes.sh` — reference genome download
- `shell/fastp_trim.sh` — Illumina trimming
- `shell/racon_ill_polish.sh` — assembly polishing
- `shell/scaffolding.sh` — scaffolding and synteny
- `shell/download_ardeidae_mito.sh` — mitogenome download
- `shell/download_busco_ardeidae.sh` — BUSCO download and annotation jobs
- `shell/mitofinder_ArdeaInsignis.sh` — *A. insignis* mitogenome extraction
- `shell/mitofinder_all_refgenomes.sh` — multispecies MitoFinder job generation
- `shell/mito_phylogeny.sh` — whole-mitogenome phylogeny
- `shell/mito_partitioned_phylogeny.sh` — partitioned mitogenome phylogeny
- `shell/busco_metaeuk_ardeidae.sh` — MetaEuk BUSCO workflow
- `shell/busco_concat_nt_phylogeny_partitioned.sh` — BUSCO nucleotide phylogeny
- `shell/popgen_map_illumina.sh` — *A. insignis* read mapping
- `shell/popgen_psmc_stringent.sh` — PSMC analysis
- `shell/popgen_roh_joint.sh` — ROH analysis
- `shell/download_outgroup_sra.sh` — outgroup read download
- `shell/fastp_trim_outgroups.sh` — outgroup read trimming
- `shell/qsub_ecmsd_outgroups.sh` — outgroup ECMSD screening
- `shell/popgen_map_outgroups_ains_ref.sh` — outgroup mapping to the *A. insignis* reference
- `shell/popgen_psmc_outgroups_stringent_ains_ref.sh` — outgroup PSMC analysis
- `shell/popgen_roh_joint_outgroups.sh` — outgroup ROH analysis
- `shell/plot_heterozygosity_100kb.sh` — heterozygosity density plotting

Supporting helper scripts used by the workflow are:

- `scripts/plot_heterozygosity_100kb.R`
- `scripts/promote_title.lua`
- `scripts/psmc_compare_plot.R`
