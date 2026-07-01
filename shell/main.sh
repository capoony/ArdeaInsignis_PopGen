#!/bin/bash
###############################################################################
# Ardea insignis Population Genomics — Master Pipeline
# Run each section manually in order; sections marked [Node02] run on the
# GPU node via SSH, all others run on nhm-phylo2.
###############################################################################

###############################################################################
# Variables
###############################################################################

WD="/media/inter/mkapun/projects/ArdeaInsignis_PopGen"
DATA="${WD}/data"
OUT="${WD}/results/denovo"

# Dorado basecalling details (Node02 / GPU — steps 1-2 are manual SSH)
SEQDATA="/media/inter/SeqData/raw/MinION/20260505_WhiteBelliedHeron/dorado"
DORADO_DIR="dorado-1.4.0-linux-x64"
DORADO="${DORADO_DIR}/bin/dorado"
MODEL="dna_r10.4.1_e8.2_400bps_sup@v5.2.0"
KIT="SQK-NBD114-24"
POD5="heron/no_sample_id/20260505_1427_MC-111359_FBF83689_88d4773b/pod5"
BAM="heron_called/heron_called.bam"
TSV="heron_called/heron_called.tsv"
FASTQ="${SEQDATA}/ardeainsignis.fastq.gz"

###############################################################################
# PART A — RAW DATA PROCESSING
###############################################################################

###############################################################################
# 1. Basecalling [Node02 — GPU required]
###############################################################################

ssh clusteradmin@10.95.0.12

mkdir -p heron
sudo mount -t cifs -o user=minionconnect //10.10.0.29/Sequenz ~/heron

curl "https://cdn.oxfordnanoportal.com/software/analysis/dorado-1.4.0-linux-x64.tar.gz" \
    -o dorado-1.4.0-linux-x64.tar.gz
tar -xzf dorado-1.4.0-linux-x64.tar.gz
${DORADO} download --model ${MODEL}

${DORADO} basecaller ${MODEL} ${POD5} \
    --trim adapters \
    --kit-name ${KIT} \
    --device cuda:all \
    > ${BAM}

${DORADO} summary ${BAM} > ${TSV}

exit   # back to nhm-phylo2

###############################################################################
# 2. Transfer basecalled data to nhm-phylo2
###############################################################################

cd ${SEQDATA}
scp clusteradmin@10.95.0.12:/home/clusteradmin/heron_called/heron_called.bam .
scp clusteradmin@10.95.0.12:/home/clusteradmin/heron_called/heron_called.tsv .

###############################################################################
# 3. QC with NanoPlot
###############################################################################

qsub "${WD}/shell/nanoplot.sh"

###############################################################################
# 4. Convert BAM to FASTQ
###############################################################################

qsub "${WD}/shell/bam2fastq.sh"

###############################################################################
# 5. Taxonomic screen with ECMSD on ONT reads (pre-assembly contamination check)
# Documentation: https://github.com/nhmvienna/ECMSD
###############################################################################

qsub "${WD}/shell/ecmsd.sh"

###############################################################################
# PART B — GENOME ASSEMBLY & SCAFFOLDING
###############################################################################

###############################################################################
# 6. De novo assembly with AutDeNovo
# Documentation: https://github.com/nhmvienna/AutDeNovo
###############################################################################

WD="/media/inter/mkapun/projects/ArdeaInsignis_PopGen"
OUT="${WD}/results/denovo"
FASTQ="/media/inter/SeqData/raw/MinION/20260505_WhiteBelliedHeron/dorado/ardeainsignis.fastq.gz"

/media/inter/pipelines/AutDeNovo/AutDeNovo_exp.sh \
    Name=ArdeaInsignis \
    OutputFolder="${OUT}" \
    ONT="${FASTQ}" \
    threads=220 \
    RAM=200 \
    RAMAssembly=1200 \
    decont=no \
    SmudgePlot=no \
    BLASTdb=/media/scratch/NCBI_nt_DB_210714/nt \
    BuscoDB=vertebrata_odb10 \
    Taxdump=/media/scratch/NCBI_taxdump/ \
    Racon=4

echo "AutDeNovo done. Output: ${OUT}"

###############################################################################
# 7. Download chromosome-scale reference genomes for scaffolding
#    Egretta eulophotes   (GCA_056459225.1)
###############################################################################

qsub "${WD}/shell/download_refgenomes.sh"

###############################################################################
# 7b. Trim Illumina reads for both A. insignis specimens with fastp
#     Ains_04  — assembly specimen (same individual as ONT data)
#     Ains_1_2 — second unrelated specimen (population genomics only)
###############################################################################

qsub "${WD}/shell/fastp_trim.sh"

###############################################################################
# 7c. Illumina polishing of ONT assembly — 2 rounds of Racon
#     Uses Ains_04 reads (same specimen as ONT assembly)
#     Requires: step 6 (AutDeNovo) + step 7b (fastp_trim)
###############################################################################

qsub "${WD}/shell/racon_ill_polish.sh"

###############################################################################
# 8. Scaffolding, synteny & visualisation
#    → see shell/scaffolding.sh  (uses Illumina-polished assembly)
###############################################################################

qsub "${WD}/shell/scaffolding.sh"

###############################################################################
# PART C — COMPARATIVE GENOMICS & PHYLOGENETICS
###############################################################################

###############################################################################
# 9. Download Ardeidae RefSeq mitogenomes + outgroup (Ciconia ciconia)
###############################################################################

qsub "${WD}/shell/download_ardeidae_mito.sh"

###############################################################################
# 10. Download Ardeidae reference genomes + run BUSCO (aves_odb10)
#     → submits one qsub job per genome
###############################################################################

qsub "${WD}/shell/download_busco_ardeidae.sh"

###############################################################################
# 11. Extract Ardea insignis mitogenome from ONT assembly (MitoFinder)
###############################################################################

qsub "${WD}/shell/mitofinder_ArdeaInsignis.sh"

###############################################################################
# 12. Extract mitogenomes from ALL Ardeidae + outgroup reference genomes
#     (MitoFinder — one qsub job per species, 32 cores each)
#     Skips species whose results/mitofinder/${SPECIES}/ already contain
#     a *mtDNA_contig*.fasta.  Run alongside step 10 / 13.
###############################################################################

qsub "${WD}/shell/mitofinder_all_refgenomes.sh"

###############################################################################
# 13. Mitogenome-based Ardeidae phylogeny — whole genome
#     MAFFT → Gblocks → IQ-TREE → ggtree
#     Automatically includes all MitoFinder results present in
#     results/mitofinder/*/  (requires steps 9, 11, 12 to be complete)
###############################################################################

qsub "${WD}/shell/mito_phylogeny.sh"

###############################################################################
# 14. Mitogenome-based Ardeidae phylogeny — gene-partitioned
#     Extract 13 CDS from GB → per-gene MAFFT → IQ-TREE MFP+MERGE → ggtree
#     (requires steps 9 + 11 to be complete)
###############################################################################

qsub "${WD}/shell/mito_partitioned_phylogeny.sh"

###############################################################################
# 15. BUSCO-based Ardeidae phylogeny — protein
#     .faa → MAFFT → IQ-TREE → ASTRAL → ggtree
#     (requires step 10 to be complete)
###############################################################################

qsub "${WD}/shell/busco_phylogeny.sh"

###############################################################################
# 16. Rerun BUSCO with MetaEuk to get nucleotide (.fna) output
#     One qsub job per species, 75 cores each.
#     Results go to results/BUSCO_metaeuk/ (separate from miniprot runs).
#     (requires step 10 genomes to be downloaded)
###############################################################################

qsub "${WD}/shell/busco_metaeuk_ardeidae.sh"

###############################################################################
# 17. BUSCO-based Ardeidae phylogeny — nucleotide
#     Reads .fna directly from MetaEuk BUSCO output → MAFFT →
#     IQ-TREE (GTR+G) → ASTRAL → ggtree
#     (requires step 16 to be complete)
###############################################################################

qsub "${WD}/shell/busco_phylogeny_nt.sh"

###############################################################################
# PART D — POPULATION GENOMICS
###############################################################################

###############################################################################
# 19. Map Illumina reads (Ains_04 + Ains_1_2) to scaffolded assembly
#     → see shell/popgen_map_illumina.sh
#     Must run after popgen_map_scaffold.sh (ref bgzip + .fai already prepared)
###############################################################################

qsub "${WD}/shell/popgen_map_illumina.sh"

###############################################################################
# 20. Demographic history — PSMC
#     (requires step 19 — Illumina BAMs for both individuals)
###############################################################################

qsub "${WD}/shell/popgen_psmc.sh"

###############################################################################
# 21. Runs of Homozygosity — ROH
#     (requires step 19 — Illumina BAMs for both individuals)
###############################################################################

qsub "${WD}/shell/popgen_roh.sh"

###############################################################################
# 22. Demographic history — GONE (LD-based Ne estimation)
#     Requires step 21 (ROH VCFs) to be complete.
#     Filters to chromosome-scale contigs (CM*), renames to integers 1..N,
#     converts to PLINK ped/map, and runs GONE with default settings.
###############################################################################

qsub "${WD}/shell/popgen_gone.sh"

###############################################################################
# 22b. Demographic history — GONE (STRINGENT)
#      Repeat-masked + CM-only contigs + stricter filters
#      (MQ≥30, BQ≥30, minDP=mean/2, maxDP=2×mean)
###############################################################################

qsub "${WD}/shell/popgen_gone_stringent.sh"

###############################################################################
# PART E — COMPARATIVE PSMC (outgroup species: A. herodias + A. cinerea)
###############################################################################

###############################################################################
# 23. Download Illumina/DNBSEQ reads for outgroup PSMC samples
#     Aher_1  SRR18034035  A. herodias  (Illumina NovaSeq; 6.5 Gb)
#     Aher_2  SRR18034036  A. herodias  (Illumina NovaSeq; 6.8 Gb)
#     Acin_1  SRR18034047  A. cinerea   (Illumina NovaSeq; 2.5 Gb)
#     Acin_2  SRR31729374  A. cinerea   (DNBSEQ-T7; 77.3 Gb → subsampled to ~25 Gb)
###############################################################################

qsub "${WD}/shell/download_outgroup_sra.sh"

###############################################################################
# 24. Trim outgroup reads with fastp
#     (requires step 23 — raw FASTQ downloaded)
###############################################################################

qsub -W block=true "${WD}/shell/fastp_trim_outgroups.sh"

###############################################################################
# 24b. Taxonomic screen with ECMSD on outgroup Illumina reads
#      (requires step 24 — trimmed reads; run before mapping/PSMC)
###############################################################################

qsub "${WD}/shell/qsub_ecmsd_outgroups.sh"

###############################################################################
# 25. Map outgroup reads to A. insignis scaffolded reference
#     Mirrors popgen_map_illumina.sh (minimap2 -x sr → fixmate → markdup)
#     (requires step 24b — ECMSD finished; step 19 — bgzip reference already built)
###############################################################################

qsub -W block=true "${WD}/shell/popgen_map_outgroups.sh"

###############################################################################
# 26. PSMC demographic history for outgroup species
#     Three parameter settings A/B/C (Hilgers 2024 artefact correction)
#     100 bootstrap replicates per sample per setting
#     Produces per-species + combined comparison plots (psmc_outgroups_plot.R)
#     (requires step 25 — outgroup BAMs)
###############################################################################

qsub -W block=true "${WD}/shell/popgen_psmc_outgroups.sh"

###############################################################################
# 26b. Demographic history — GONE outgroups (STRINGENT, Aher_1 + Aher_2)
#      Uses A. cinerea reference scaffolds ≥250 kb, repeat masking,
#      and stringent quality/depth thresholds.
###############################################################################

qsub "${WD}/shell/popgen_gone_outgroups_stringent.sh"

###############################################################################
# PART F — REPORTING
###############################################################################

###############################################################################
# 27. GBIF Occurrence Map for Tityra
###############################################################################

qsub -W block=true -e /dev/null -o /dev/null << 'EOF'
#!/bin/bash
Rscript /media/inter/mkapun/projects/Tityra/scripts/plot_GBIF_map.R \
    /media/inter/mkapun/projects/Tityra
EOF

###############################################################################
# 28. Convert README.md to PDF report
###############################################################################

pandoc "${WD}/README.md" \
    --output "${WD}/Ardea_insignis_assembly_report.pdf" \
    --from markdown \
    --lua-filter="${WD}/scripts/promote_title.lua" \
    --pdf-engine=xelatex \
    --variable geometry:margin=2cm \
    --variable fontsize=11pt \
    --variable mainfont="DejaVu Sans" \
    --variable monofont="DejaVu Sans Mono" \
    --variable colorlinks=true \
    --variable linkcolor=blue \
    --variable urlcolor=blue \
    --highlight-style=monochrome \
    --variable "header-includes=\\usepackage{float}\\floatplacement{figure}{H}" \
    --toc \
    --toc-depth=3 \
    --resource-path="${WD}" \
    --standalone
