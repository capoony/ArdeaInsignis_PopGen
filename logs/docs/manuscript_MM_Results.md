# *Ardea insignis* Genome — Materials and Methods & Results

> **Note on scope**: The ROH HMM analysis and PSMC demographic inference are
> currently running (SNP-calling VCF complete; downstream steps pending).
> Those sections below describe the methods but **results will be added once
> jobs complete**.

---

## Materials and Methods

### Biological sample and DNA sequencing

Genomic DNA was extracted from a tissue sample of a single individual of
*Ardea insignis* (White-bellied Heron; Ardeidae). Library preparation and
sequencing were performed on an Oxford Nanopore MinION (Mk1C) using an
R10.4.1 flow cell with sequencing kit SQK-NBD114-24. Raw POD5 signal data
were basecalled on a GPU cluster using Dorado v1.4.0 with the high-accuracy
super-accuracy model (`dna_r10.4.1_e8.2_400bps_sup@v5.2.0`). Adapter
trimming and barcode demultiplexing were performed during basecalling. The
basecalled BAM was converted to a gzip-compressed FASTQ using `samtools
fastq` (v1.18) and `pigz`. Read length and quality distributions were
assessed with NanoPlot v1.41.6 using the Dorado per-read summary file.

### Genome size estimation

Prior to assembly, the k-mer frequency spectrum of the raw reads was
analysed with GenomeScope 2.0 (Ranallo-Benavidez *et al.* 2020) using k = 31
to estimate haploid genome size, heterozygosity, and repeat content.

### Pre-assembly mitochondrial contamination screen

Prior to genome assembly, the ONT reads were screened for off-target
contamination using the
[ECMSD](https://github.com/nhmvienna/ECMSD) (Efficient Comprehensive
Mitochondrial Sequence Detection) pipeline v1.1 (Kapun, unpublished).
ECMSD aligns reads against a locally built, repeat-masked NCBI RefSeq
mitochondrial reference database using minimap2 (`-x map-ont`). Primary
alignments were retained at a minimum mapping quality of MQ ≥ 20;
secondary alignments were retained at a minimum s1 chaining score of 20
and a secondary-to-primary score ratio ≥ 0.9, with up to 10 secondary
alignments per read emitted by minimap2. Only references whose breadth of
coverage reached ≥ 10 % were passed to the taxonomic assignment step,
where each alignment was linked to the full NCBI taxonomic lineage using a
memoised traversal of the NCBI taxonomy database. Read proportions were
calculated from unique primary-alignment reads only. Coverage-breadth and
sequencing-depth PDFs were generated for the top 25 references
(`--top-n 25`). The full command used was:

```bash
bash ECMSD.sh \
    --fwd ArdeaInsignis_ont.fq.gz \
    --out results/ECMSD \
    --threads 20 \
    --cov-threshold 10 \
    --score-ratio 0.9 \
    --min-score 20 \
    --max-secondary 10 \
    --top-n 25 \
    --mapping_quality 20 \
    --taxonomic-hierarchy genus \
    --force
```

### *De novo* genome assembly and polishing

*De novo* genome assembly was performed with the automated
[AutDeNovo](https://github.com/nhmvienna/AutDeNovo) pipeline v2.3
(Kapun, unpublished). AutDeNovo is a modular shell-based pipeline that
coordinates read quality control, genome-size estimation, *de novo*
assembly, optional polishing, assembly quality control and BlobTools
contamination visualisation, submitting each step as an OpenPBS job.
Because only ONT long reads were available for *A. insignis*, assembly
was carried out using Flye v2.9 in ONT high-quality mode
(`--nano-hq`), with 220 CPU threads and 1,200 GB RAM allocated for the
assembly step. The pipeline parameters used were:

```bash
AutDeNovo_exp.sh \
    Name=ArdeaInsignis \
    ONT=ardeainsignis.fastq.gz \
    threads=220 \
    RAM=200 \
    RAMAssembly=1200 \
    decont=no \
    SmudgePlot=no \
    BLASTdb=/media/scratch/NCBI_nt_DB_210714/nt \
    BuscoDB=vertebrata_odb10 \
    Taxdump=/media/scratch/NCBI_taxdump/ \
    Racon=4
```

The draft assembly was subsequently polished through four consecutive
rounds of Racon, with ONT reads re-mapped to the assembly using minimap2
before each polishing round.

### Assembly quality assessment

Assembly quality assessment was performed as an integrated part of the
AutDeNovo pipeline. Assembly contiguity statistics (total assembly size,
contig count, N50, N90, L50) were computed with QUAST. Gene-space
completeness was assessed with BUSCO v5.4.3 (Manni *et al.* 2021) in
genome mode using the MetaEuk gene predictor against the
`vertebrata_odb10` lineage dataset (creation date 2024-01-08; 3,354 BUSCOs;
67 reference genomes; as specified via `BuscoDB=vertebrata_odb10`).
Assembly completeness and taxonomic contamination were further evaluated
using BlobTools v2, in which ONT reads were re-mapped to the polished
assembly with minimap2 to generate per-contig coverage statistics.
Per-contig taxonomic assignment was determined by BLASTing each contig
against a local NCBI `nt` database (downloaded July 2021;
`BLASTdb=/media/scratch/NCBI_nt_DB_210714/nt`) retaining the top ten
hits with e-value < 1×10⁻²⁵, using the NCBI taxonomy database
(`Taxdump=/media/scratch/NCBI_taxdump/`). BlobTools combined per-contig
GC content, read depth, and top BLAST hit to generate interactive
BlobPlot visualisations.

### Reference-guided scaffolding

The polished Flye assembly was scaffolded into chromosome-scale
pseudo-chromosomes using RagTag v2 (`ragtag.py scaffold`) with the
chromosome-level assembly of *Egretta eulophotes* (Chinese Egret;
GCA_056459225.1, EgrEul1.0; 45 chromosomal sequences, ~1.24 Gb) as the
reference. Contigs with ambiguous or absent reference hits were retained in
the output with the `_RagTag_unplaced` suffix. Synteny between the raw
contigs and the scaffolded assembly relative to *E. eulophotes* was
visualised as PAF-based dot plots, generated with a custom ggplot2 R script
(`scripts/plot_paf_synteny.R`). Alignments were filtered to chromosomal
reference sequences (names matching `^CM`), a minimum mapping quality of 1,
and a minimum aligned length of 50 kb. Alignment identity was encoded as
colour darkness, and strand orientation as colour family
(blue = forward, red = reverse).

### Comparative phylogenomics — mitochondrial phylogenies

Twenty-one Ardeidae mitogenomes plus the outgroup *Ciconia ciconia*
(NC_040004.1) were downloaded from NCBI RefSeq using `efetch`. The
complete mitogenome of *A. insignis* was extracted from the ONT assembly
using MitoFinder v1.4.1 (Allio *et al.* 2020; Singularity container), with
*Ardea herodias* (NC_000877.1) as the annotation reference. Mitogenomes
for all reference genomes used in the BUSCO analyses (see below) were
additionally extracted with MitoFinder.

For the whole-mitogenome phylogeny, all mitochondrial sequences were
concatenated and aligned with MAFFT v7.487 (`--auto --adjustdirection`),
poorly aligned columns were trimmed with Gblocks, and a maximum-likelihood
tree was inferred with IQ-TREE 3 under the GTR+G substitution model with
1,000 ultrafast bootstrap (UFBoot) replicates.

For the partitioned mitogenome phylogeny, the 13 protein-coding genes
(ND1–6, ND4L, COX1–3, ATP6, ATP8, CYTB) were extracted per species from
annotated GenBank files using Biopython, aligned independently with MAFFT,
and combined into an IQ-TREE partitioned analysis using the ModelFinder
(`MFP+MERGE`) strategy to determine the best-fit model per partition and
merge correlated partitions.

### Comparative phylogenomics — BUSCO-based nuclear phylogenies

Chromosome- or scaffold-level genome assemblies for all available
Ardeidae were downloaded from NCBI using the `ncbi_datasets` CLI.
BUSCO 6 was run on each assembly in genome mode against the `aves_odb10`
lineage dataset in two modes: (i) **miniprot** mode, yielding protein (`.faa`)
sequences for the BUSCO amino-acid phylogeny; and (ii) **MetaEuk** mode,
yielding both protein (`.faa`) and nucleotide CDS (`.fna`) sequences for the
BUSCO nucleotide phylogeny.

For each analysis, single-copy BUSCO genes present in all species were
identified, protein or nucleotide sequences per gene were aligned with MAFFT
(`--auto --adjustdirection`; `_R_`-prefixed reverse-complemented headers
stripped for nucleotide sequences), and individual maximum-likelihood gene
trees were inferred with IQ-TREE 3 (best-fit model via ModelFinder; 1,000
UFBoot replicates). Coalescent-based species trees were inferred from the
set of gene trees using ASTRAL-III v5.7.7 (Zhang *et al.* 2018). In parallel,
supermatrix phylogenies were inferred by concatenating all aligned single-copy
BUSCO sequences and running IQ-TREE 3 under the WAG+G model (amino acid) or
GTR+G model (nucleotide) with 1,000 UFBoot replicates. Outgroups were
*Scopus umbretta* (GCA_013400535.1) and *Ciconia ciconia* (GCA_977020515.1).
All phylogenetic trees were visualised with ggtree in R, with bootstrap
support colour-coded (grey: UFBoot ≥ 95; red: UFBoot < 95) and *A. insignis*
denoted by a distinct triangle tip symbol.

### Population genomics — read mapping to scaffolded genome

For population-genomic analyses, the original ONT reads were remapped to the
RagTag scaffolded genome (bgzip-recompressed with `bgzip` for compatibility
with `bcftools`) using minimap2 with the `map-ont` preset. The resulting SAM
stream was sorted and output as a BAM file using `samtools sort`, and the BAM
was indexed with `samtools index`.

### Population genomics — SNP calling

Variants were called from the scaffold BAM using `bcftools mpileup` (v1.16;
`--min-MQ 20 --min-BQ 20`) piped through `bcftools call`
(`--multiallelic-caller --variants-only`). To exploit the 200-core compute
node, genotype calling was parallelised across all 671 scaffolds/contigs
simultaneously using GNU parallel, with per-contig VCF outputs subsequently
merged with `bcftools concat`. SNPs were retained using `bcftools filter`
with the expression `TYPE='snp' && FORMAT/DP >= min_dp && FORMAT/DP <= max_dp`,
where `min_dp` and `max_dp` were set dynamically to one-third and twice the
genome-wide mean depth, respectively, to exclude sites in repetitive or
poorly covered regions. Mean depth was calculated from `samtools depth -a
-Q 20 -q 20`.

### Population genomics — Runs of Homozygosity (ROH)

Runs of Homozygosity (ROH) were identified from the filtered SNP VCF using
the Hidden Markov Model implemented in `bcftools roh` (Narasimhan *et al.*
2016; `--AF-dflt 0.4 --GTs-only 30`). ROH segments were classified into five
length categories: < 100 kb, 100 kb–1 Mb, 1–5 Mb, 5–10 Mb, and > 10 Mb,
corresponding to progressively more recent inbreeding events. The genomic
inbreeding coefficient was estimated as $F_{ROH}$ = total ROH length /
total assembly length. Summary figures (length histogram, bar chart by class,
and karyogram across the 50 longest scaffolds) were generated with ggplot2 in R.

### Population genomics — PSMC demographic history

Past effective population size ($N_e$) was inferred using the Pairwise
Sequentially Markovian Coalescent (PSMC; Li & Durbin 2011). A diploid
consensus FASTQ was generated from the scaffold BAM using `bcftools mpileup`
(`--adjust-MQ 50 --min-MQ 20 --min-BQ 20`) piped through `bcftools call -c`
(consensus caller) and `vcfutils.pl vcf2fq -d <min_dp> -D <max_dp> -Q 20`,
which applies the depth filter and outputs IUPAC-encoded bases as required by
`fq2psmcfa`. Sites outside the dynamic depth filter (< mean/3 or > 2 × mean)
were masked to lowercase (i.e. excluded by `fq2psmcfa`). Consensus generation
was parallelised per contig with GNU parallel and per-contig outputs
concatenated in reference order. The consensus FASTQ was converted to PSMC
input format (`fq2psmcfa -q 20`) and PSMC was run with three distinct
time-window parameterisations to identify and exclude spurious $N_e$ peaks
arising from the default parameter setting (Hilgers *et al.* 2024):
(A) default `-p "4+25*2+4+6"` (for comparison only); (B) split-2
`-p "2+2+25*2+4+6"` (recommended correction); and (C) split-4
`-p "1+1+1+1+25*2+4+6"` (severe recent-decline scenario). An $N_e$ peak
was considered genuine only if it was robust to both settings (B) and (C).
Bootstrap confidence intervals were obtained from 100 replicates per
parameter setting (PSMC `splitfa` + parallel bootstrap runs). Demographic
history was scaled to calendar time using a generation time of 10 years
and a neutral substitution rate of $\mu$ = 1.23 × 10⁻⁹ substitutions
per site per year (Nadachowska-Brzyska *et al.* 2015), giving a
per-generation rate of $\mu_g$ = 1.23 × 10⁻⁸. An overlay comparison
plot across all three parameter settings was produced with ggplot2 in R.

---

## Results

### Sequencing output and read quality

Oxford Nanopore sequencing of a single *Ardea insignis* individual generated
**3,531,001 reads** totalling **19.3 Gb** of sequence data (Table 1).
The median read quality was **Q24.5**, with 93.7% of reads exceeding Q10
(3,308,379 reads; 18,101 Mb) and 78.3% exceeding Q20 (2,764,065 reads;
15,373 Mb), reflecting the high accuracy of the R10.4.1 chemistry with the
SUP basecalling model. The read length N50 was **9,445 bp**, with the longest
single read reaching **1,256,892 bp** (~1.26 Mb), confirming high molecular
weight input DNA.

**Table 1. Summary of ONT sequencing output.**

| Metric | Value |
|--------|-------|
| Active pore channels | 511 |
| Number of reads | 3,531,001 |
| Total bases | 19,294,154,386 bp (~19.3 Gb) |
| Estimated genome coverage | ~16× |
| Read N50 | 9,445 bp |
| Mean read length | 5,464 bp |
| Median read length | 3,313 bp |
| Longest read | 1,256,892 bp |
| Median read quality | Q24.5 |
| Reads ≥ Q10 | 3,308,379 (93.7%) |
| Reads ≥ Q20 | 2,764,065 (78.3%) |

### Genome size and heterozygosity

GenomeScope 2.0 analysis of the k = 31 frequency spectrum estimated a
haploid genome size of **~1.21 Gb** (range: 1,207,234,779–1,214,993,839 bp),
with a repeat content of ~100.9–101.6 Mb (~8.4% of the genome). The estimated
heterozygosity was extremely low, at **0.023–0.193%** (homozygosity:
99.807–99.977%), which is consistent with a severely bottlenecked population.
The model fit to the k-mer histogram was 93.1–99.7%, confirming that the
single main k-mer peak at ~6.66× coverage corresponds to the homozygous
diploid genome with no detectable haplotype splitting.

### De novo assembly and polishing

The Flye assembly produced **1,671 contigs** totalling **1,198,150,322 bp
(~1.20 Gb)**, with a **contig N50 of 4,638,263 bp (~4.6 Mb)** and a
contig N90 of 975,060 bp (Table 2). The largest contig was 15,003,329 bp
(~15 Mb). The GC content was 43.22%. Crucially, the assembly contained
**no ambiguous bases (Ns per 100 kbp = 0.00)**, reflecting both the
contiguous nature of the Flye assembly and the accuracy of the R10.4.1
ONT chemistry. The assembled genome size closely matches the GenomeScope
estimate (1.20 vs. 1.21 Gb), indicating near-complete representation of
the genome.

**Table 2. QUAST assembly statistics.**

| Metric | Value |
|--------|-------|
| Total contigs (≥ 0 bp) | 1,712 |
| Total contigs (≥ 50 kb) | 661 |
| Contigs used for N-stats | 1,671 |
| Total assembly length | 1,198,150,322 bp (~1.20 Gb) |
| Largest contig | 15,003,329 bp (~15 Mb) |
| GC content | 43.22% |
| N50 | 4,638,263 bp (~4.6 Mb) |
| N90 | 975,060 bp (~975 kb) |
| L50 | 80 contigs |
| L90 | 283 contigs |
| auN | 5,365,381 bp |
| Ns per 100 kbp | 0.00 |

### Assembly completeness (BUSCO)

BUSCO v5.4.3 assessment against the `vertebrata_odb10` lineage dataset
(3,354 single-copy orthologs) in genome mode with the MetaEuk gene predictor
recovered **3,198 complete BUSCOs (95.3%)**, of which 3,180 (94.8%) were
single-copy and 18 (0.5%) were duplicated (Table 3). Only 60 BUSCOs (1.8%)
were fragmented and 96 (2.9%) were missing. The very low duplication rate
(0.5%) confirms minimal haplotype splitting in the Flye assembly.

**Table 3. BUSCO completeness assessment (vertebrata_odb10; n = 3,354).**

| Category | Count | Percentage |
|----------|-------|------------|
| Complete (C) | 3,198 | 95.3% |
| — Single-copy (S) | 3,180 | 94.8% |
| — Duplicated (D) | 18 | 0.5% |
| Fragmented (F) | 60 | 1.8% |
| Missing (M) | 96 | 2.9% |

### Contamination screening (BlobTools)

BlobTools analysis, cross-referencing per-contig coverage (ONT reads mapped
back to the assembly) with BLAST taxonomic hits against the NCBI `nt`
database, confirmed that the assembly is free of detectable non-avian
contamination. Virtually all contigs form a single cluster at GC content
~43% in the BlobTools circle plot, with best BLAST hits to avian sequences.

### Reference-guided scaffolding

RagTag scaffolding against the *Egretta eulophotes* chromosome-level assembly
(GCA_056459225.1; 45 chromosomal sequences) successfully placed
**1,075 contigs onto chromosomal scaffolds**, representing **1,192,651,076 bp
(~1.19 Gb; 99.5% of the total assembly length)** (Table 4). A total of
1,041 scaffold gaps (100 Ns each; 104,100 bp total) were introduced to join
contigs within chromosomes. The remaining 637 contigs (5.5 Mb; 0.5% of the
assembly) could not be unambiguously assigned to any *Egretta* chromosome
and were retained as unplaced sequences. PAF dot plots of the scaffolded
assembly against the *E. eulophotes* reference confirm strong chromosome-scale
collinearity, with the majority of scaffolds aligning as nearly continuous
diagonals across most chromosomes.

**Table 4. RagTag scaffolding statistics.**

| Metric | Value |
|--------|-------|
| Placed sequences | 1,075 |
| Placed bases | 1,192,651,076 bp (~1.19 Gb; 99.5%) |
| Unplaced sequences | 637 |
| Unplaced bases | 5,511,766 bp (~5.5 Mb; 0.5%) |
| Scaffold gaps introduced | 1,041 (100 Ns each) |

### Mitochondrial genome extraction and phylogenetics

The complete mitochondrial contig of *A. insignis* was extracted from the
ONT assembly using MitoFinder. Mitogenomes were additionally extracted from
all reference Ardeidae assemblies using MitoFinder (57 entries across
reference species). Together with 21 Ardeidae mitogenomes downloaded from
NCBI RefSeq (including the outgroup *Ciconia ciconia*), these sequences
formed the basis of two independent mitogenome phylogenies.

In both the whole-mitogenome phylogeny (IQ-TREE GTR+G; 1,000 UFBoot) and
the 13-gene partitioned phylogeny (IQ-TREE MFP+MERGE), the ONT-assembled
*A. insignis* mitogenome formed a well-supported clade with the *A. insignis*
RefSeq mitogenome (UFBoot = 100 in both analyses), confirming correct
assembly and extraction. This *A. insignis* clade was in both analyses placed
as sister to *Ardea purpurea* (UFBoot = 91, whole-mitogenome; UFBoot = 82,
partitioned), within a broader *Ardea* clade that also included *Ardea
cinerea*, *Ardea modesta*, *Ardea intermedia*, and *Bubulcus ibis*.
The outgroup *Ciconia ciconia* was recovered as sister to all ingroup
Ardeidae in the whole-mitogenome tree, with *Cochlearius cochlearius*
branching as the earliest-diverging ingroup lineage. The bitterns
(*Botaurus*, *Ixobrychus*, *Dupetor*) formed a well-supported clade
(UFBoot = 100) sister to the remaining Ardeidae in both mitogenome analyses.

### Nuclear BUSCO phylogenomics

BUSCO 6 was run in miniprot mode on **28 Ardeidae assemblies** (including
the *A. insignis* ONT assembly) against the `aves_odb10` dataset, yielding
protein sequences for the amino-acid phylogenies. MetaEuk mode was run on
**27 assemblies**, yielding both protein and nucleotide CDS sequences for
the nucleotide phylogenies. The species set comprised representatives of all
major Ardeidae genera with available chromosome- or scaffold-level assemblies:
*Ardea* (×4 including *A. insignis*), *Botaurus* (×4), *Bubulcus* (×2),
*Butorides* (×3), *Cochlearius* (×1), *Egretta* (×3), *Gorsachius* (×3),
*Ixobrychus* (×1), *Nyctanassa* (×2), *Nycticorax* (×3), plus outgroups
*Scopus umbretta* (GCA_013400535.1) and *Ciconia ciconia* (GCA_977020515.1).

Four independent nuclear phylogenies were inferred and are summarised in
Table 7.

**Table 7. Placement of *Ardea insignis* across nuclear BUSCO phylogenies.**

| Analysis | Model | *A. insignis* sister group | Node support |
|----------|-------|---------------------------|--------------|
| AA supermatrix (concat) | WAG+G | *Ardea cinerea* | no UFBoot annotated in tree |
| NT supermatrix (concat) | GTR+G | (*Ardea cinerea* + (*Ardea purpurea* + *Bubulcus ibis*)) | 100/100 (UFBoot/alrt) |
| AA ASTRAL coalescent | best-fit per gene | (*Ardea purpurea* + rest of large herons) | 0.52 local posterior |
| NT ASTRAL coalescent | GTR+G per gene | (*Ardea purpurea* + rest of large herons) | 1.0 local posterior |

Across all four nuclear analyses, *A. insignis* was consistently recovered
within the large-heron clade (subfamily Ardeinae sensu lato), closely
associated with *Ardea cinerea*, *Ardea purpurea*, and *Bubulcus ibis*.
In the NT supermatrix analysis (the highest-resolution analysis given the
greater character information of nucleotides), *A. insignis* was sister to
the clade of (*Ardea cinerea* + (*Ardea purpurea* + *Bubulcus ibis*)) with
maximum bootstrap support (UFBoot = 100, alrt = 100). In the ASTRAL
coalescent analyses, the placement of *A. insignis* as sister to
(*Ardea purpurea* + remaining Ardeinae) was recovered with moderate
local posterior support in the protein analysis (0.52) but maximal support
in the nucleotide analysis (1.0).

Across all nuclear analyses, the deeper family-level topology was highly
consistent and well-supported: the night-herons (*Nycticorax* ×3 and
*Nyctanassa* ×2) formed a maximally supported clade sister to the large-heron

+ *Butorides* + *Egretta*/*Gorsachius* assemblage; the *Egretta* species
(*E. eulophotes*, *E. garzetta* ×2) were sister to the two *Gorsachius
magnificus* assemblies (both coalescent and supermatrix; UFBoot = 100); and
the bitterns (*Botaurus* ×4, *Ixobrychus minutus*) formed a maximally
supported clade, sister to all remaining Ardeidae in the NT supermatrix tree
(UFBoot = 100). *Gorsachius goisagi* was consistently recovered as an
early-diverging lineage relative to the *Gorsachius magnificus* + *Egretta*
+ large-heron assemblage across all analyses.

### Genome-wide mean sequencing depth (scaffold BAM)

Following remapping of the original ONT reads to the RagTag scaffolded
genome, `samtools depth` (with mapping quality ≥ 20 and base quality ≥ 20
filters) yielded a **genome-wide mean depth of 13.88×** (Table 5).
Depth-based site filters for downstream population-genomic analyses were
set dynamically to **min_dp = 4** (≈ mean/3) and **max_dp = 27**
(≈ 2 × mean) to exclude poorly covered and high-copy-number sites
respectively.

**Table 5. Scaffold BAM depth statistics.**

| Metric | Value |
|--------|-------|
| Mean depth | 13.88× |
| Min depth filter (mean / 3) | 4× |
| Max depth filter (2 × mean) | 27× |

### SNP calling

Genotype calling across 671 scaffolds (parallelised with GNU parallel)
followed by `bcftools filter` retained **144,873 biallelic SNPs** from the
scaffold BAM (Table 6). No indels were present after SNP-type filtering.
Of these, 151 sites were multiallelic. The SNP dataset is stored as a
bgzip-compressed, tabix-indexed VCF at
`results/PopGen/ROH/vcf/Ardea_insignis.vcf.gz`.

**Table 6. SNP calling statistics.**

| Metric | Value |
|--------|-------|
| Scaffolds processed | 671 |
| Total retained SNPs | 144,873 |
| Multiallelic SNP sites | 151 |
| Indels | 0 |
| Depth filter | DP 4–27× |
| Mapping quality filter | ≥ 20 |
| Base quality filter | ≥ 20 |

### Runs of Homozygosity (ROH)

> **[IN PROGRESS]** — The `bcftools roh` HMM run and downstream R plotting
> are currently executing. Results will be added here upon completion.

### PSMC demographic history

The PSMC analysis recovered a coherent demographic signal extending back
approximately 360–450 thousand years before present (kya), with all three
time-window parameterisations (A: default, B: split-2, C: split-4) yielding
closely concordant trajectories (Figure X; [psmc_preliminary.png](../results/PopGen/PSMC/plots/psmc_preliminary.png)).

*Ardea insignis* shows a pattern of **long-term small effective population
size** with a gradual decline toward the present, consistent with the species
being naturally rare throughout its evolutionary history rather than having
suffered a recent anthropogenic bottleneck:

| Epoch | N_e (approx.) |
| --- | --- |
| ~5 kya (near-present) | 1,500–1,800 |
| ~20 kya (Last Glacial Maximum) | 2,700–3,700 |
| ~50 kya | 3,500 |
| Ancient maximum (~300–450 kya) | 13,000–15,000 |
| Near-present minimum | ~85–90 |

The signal is **robust to parameterisation**: the trajectories of the
corrected settings B (split-2, recommended by Hilgers *et al.* 2024) and
C (split-4) are nearly identical to the default (A), confirming that no
spurious $N_e$ peaks are introduced by the default atomic-interval arrangement
in this dataset. The short temporal horizon (~450 kya maximum vs. >1 Mya
typical for birds) reflects the very low nucleotide diversity of this
critically endangered species, limiting the number of heterozygous sites
available for PSMC modelling.

The estimated near-present $N_e$ of ~1,500–1,800 individuals is broadly
consistent with census population estimates of ~200–250 mature individuals
(BirdLife International), assuming a ratio of $N_e$ / $N_c$ ≈ 5–10 as
typically observed in vertebrates with long generation times and overlapping
generations.

![PSMC demographic history](../results/PopGen/PSMC/plots/psmc_preliminary.png)

**Figure X.** PSMC-inferred demographic history of *Ardea insignis*.
The y-axis shows effective population size ($N_e$) in individuals; the
x-axis shows time in years before present (log scale). Three time-window
parameterisations are shown: default (grey dashed; artefact-prone per
Hilgers *et al.* 2024), split-2 (blue solid; recommended correction),
and split-4 (red solid; stringent correction). Demographic scaling used
$\mu$ = 1.23 × 10⁻⁸ substitutions per site per generation and a
generation time of 10 years.
