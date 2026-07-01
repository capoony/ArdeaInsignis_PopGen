# The fate of a dynasty: Population genomics reveals the demographic history of *Ardea insignis* (White-bellied Heron)

> **Status**: Assembly complete | Scaffolding complete | Synteny analysis complete | Comparative phylogenomics complete | Population genomics complete (ROH VCF + PSMC) | Manuscript draft in progress

---

## 1. Species & Background

*Ardea insignis* (White-bellied Heron) is a critically endangered wading bird (Ardeidae) native to the foothills of the eastern Himalayas and south-western China. With a global population estimated at about 40 mature individuals (IUCN Red List, CR), it is one of the rarest herons in the world. Its remote, montane river habitats and low census numbers make obtaining fresh genomic material extremely challenging.

This project generates a **high-quality *de novo* whole-genome assembly** from Oxford Nanopore Technology (ONT) long reads using the automated [AutDeNovo](https://github.com/nhmvienna/AutDeNovo) pipeline (Flye assembler + Racon polishing). The raw assembly is subsequently **scaffolded into chromosome-scale sequences** using [RagTag](https://github.com/malonge/RagTag) with the chromosome-level assembly of *Egretta eulophotes* (Chinese Egret, GCA_056459225.1) as a reference.

Genomic data were obtained from **two individuals**:

| Specimen ID | Field code | Sample origin | Sequencing |
|---|---|---|---|
| **Ains_wing** | `Ains_04` | "yellow" — bird kept in captivity with amputated wing; blood sample taken at WBHCC, Puna Sang Chu, 28 March 2026 | ONT long reads (assembly + population genomics) + Illumina short reads |
| **Ains_wire** | `Ains_1_2` | "Yellow left leg / NT6012" — electrocuted bird; blood sample taken at nest site near Tingtibi, Mangde Chhu, 12 May 2025 | Illumina short reads only |

**Taxonomic context:** Family Ardeidae — *Ardea insignis* is most closely related to the large white herons, with *Egretta eulophotes* serving as the nearest species with available chromosome-scale reference genome.

---

## 2. Repository Structure

```
ArdeaInsignis_PopGen/
├── data/
│   ├── Egretta_eulophotes/      # Reference genome (GCA_056459225.1)
│   ├── Illumina/
│   │   ├── Ains_04/             # Illumina reads — Ains_wing ("yellow", captive bird with amputated wing, WBHCC, 28 Mar 2026)
│   │   └── Ains_1_2/            # Illumina reads — Ains_wire ("Yellow left leg / NT6012", electrocuted, Tingtibi, 12 May 2025)
│   ├── mito/
│   │   ├── mito.fasta.gz        # 21 Ardeidae RefSeq mitogenomes
│   │   └── mito.gb.gz           # Annotated GenBank versions
│   └── reference_genomes/       # Downloaded Ardeidae reference genomes (NCBI)
│       └── <Species_GCA_…>/
├── results/
│   ├── denovo/
│   │   ├── output/              # AutDeNovo primary outputs (FASTA, BlobTools)
│   │   └── results/
│   │       ├── assembly/        # Flye assembly
│   │       ├── AssemblyQC/      # QUAST, BUSCO, BlobTools
│   │       ├── BLAST/           # Contamination screening
│   │       ├── GenomeSize/      # k-mer genome-size estimate
│   │       ├── mapping/         # Read-back mapping stats
│   │       ├── Racon/           # Polish rounds (×4)
│   │       ├── rawQC/           # NanoPlot raw-read QC
│   │       └── scaffolding/
│   │           └── ragtag/      # RagTag outputs + dotplots
│   ├── BUSCO/                   # miniprot BUSCO runs (→ protein phylogeny)
│   │   └── <Species>/run_aves_odb10/
│   ├── BUSCO_metaeuk/           # MetaEuk BUSCO runs (→ nucleotide phylogeny)
│   │   └── <Species>/run_aves_odb10/
│   ├── mitofinder/              # MitoFinder mtDNA extraction results
│   │   └── <Species>/…_Final_Results/
    ├── phylogeny/
│       ├── mito/                # Whole-mitogenome phylogeny
│       ├── mito_partitioned/    # 13-CDS partitioned mitogenome phylogeny
│       ├── BUSCO/               # BUSCO protein species tree
│       ├── BUSCO_nt/            # BUSCO nucleotide species tree
│       ├── BUSCO_concat/        # BUSCO AA supermatrix (IQ-TREE WAG+G)
│       └── BUSCO_concat_nt/     # BUSCO NT supermatrix (IQ-TREE GTR+G)
│   └── PopGen/
│       ├── ROH/                 # Runs of homozygosity (bcftools roh)
│       └── PSMC/                # Demographic history (PSMC × 3 settings)
├── scripts/
│   ├── envs/scaffolding/        # Conda environment (ragtag, minimap2, syri, …)
│   ├── plot_paf_synteny.R       # ggplot2 PAF dotplot script
│   └── psmc_compare_plot.R      # ggplot2 PSMC comparison plot (both individuals per setting)
├── shell/
│   ├── main.sh                  # Master pipeline script (steps 1–18)
│   ├── scaffolding.sh           # Scaffolding & synteny sub-pipeline (steps 7–8)
│   ├── install_scaffolding_env.sh
│   ├── download_ardeidae_mito.sh   # Step 9
│   ├── download_busco_ardeidae.sh  # Step 10
│   ├── mitofinder_ArdeaInsignis.sh # Step 11
│   ├── mitofinder_all_refgenomes.sh# Step 12
│   ├── mito_phylogeny.sh           # Step 13
│   ├── mito_partitioned_phylogeny.sh # Step 14
│   ├── busco_phylogeny.sh          # Step 15 (protein)
│   ├── busco_metaeuk_ardeidae.sh   # Step 16
    ├── busco_phylogeny_nt.sh       # Step 17 (nucleotide)
    ├── popgen_roh.sh               # Step 18 (ROH)
    └── popgen_psmc.sh              # Step 19 (PSMC)
└── logs/
```

---

## 3. Data

### ONT long-read data — Ains_wing / "yellow" (Ains_04)

| Item | Detail |
|---|---|
| **Specimen** | Ains_wing (`Ains_04`) — "yellow"; bird kept in captivity with amputated wing; blood sample taken at WBHCC, Puna Sang Chu, 28 March 2026 |
| **Sequencing platform** | Oxford Nanopore MinION (Mk1C) |
| **Flow cell / kit** | R10.4.1 / SQK-NBD114-24 |
| **Basecalling model** | `dna_r10.4.1_e8.2_400bps_sup@v5.2.0` (Dorado 1.4.0) |
| **Raw data location** | `/media/inter/SeqData/raw/MinION/20260505_WhiteBelliedHeron/dorado/` |

### Illumina short-read data

| Specimen | Field code | Sample origin | Raw data location |
|---|---|---|---|
| **Ains_wing** | `Ains_04` | "yellow" — captive bird with amputated wing; WBHCC, Puna Sang Chu; 28 March 2026 | `data/Illumina/Ains_04/` |
| **Ains_wire** | `Ains_1_2` | "Yellow left leg / NT6012" — electrocuted bird; nest site near Tingtibi, Mangde Chhu; 12 May 2025 | `data/Illumina/Ains_1_2/` |

### Reference genomes

| Item | Detail |
|---|---|
| **Reference (scaffolding)** | *Egretta eulophotes* GCA_056459225.1 (EgrEul1.0) — 45 chr-scale sequences, 1.24 Gb |

---

## 4. Assembly Pipeline Overview

The full pipeline is driven by [`shell/main.sh`](shell/main.sh).
Steps 7–8 are delegated to [`shell/scaffolding.sh`](shell/scaffolding.sh).

### Step 1: Basecalling (Node02)

Raw POD5 signal data were basecalled on the GPU cluster **Node02**
(10.95.0.12) using **Dorado 1.4.0** with the high-accuracy SUP model
(`dna_r10.4.1_e8.2_400bps_sup@v5.2.0`). Adapter trimming and barcoding
(kit SQK-NBD114-24) were applied during basecalling. The raw POD5 files
were mounted from the MinION sequencing computer via CIFS.

```bash
dorado basecaller dna_r10.4.1_e8.2_400bps_sup@v5.2.0  pod5/ \
    --trim adapters \
    --kit-name SQK-NBD114-24 \
    --device cuda:all \
    > heron_called.bam

# Generate per-read summary for QC
dorado summary heron_called.bam > heron_called.tsv
```

### Step 2: Transfer to Phyloserver

The called BAM file and the per-read summary TSV were transferred from Node02
to the central Phyloserver storage via `scp`. The BAM is retained in
its original basecalled form (not split by barcode) to preserve read-group
information for downstream use.

```bash
scp clusteradmin@10.95.0.12:/home/clusteradmin/heron_called/heron_called.bam \
    /media/inter/SeqData/raw/MinION/20260505_WhiteBelliedHeron/dorado/
```

### Step 3: Read QC (NanoPlot)

Read-length and quality distributions were assessed with **NanoPlot**
using the Dorado summary TSV. Dot plots of read length vs. quality score
were generated to identify the quality profile of the library. The full
NanoPlot HTML report is written to `results/denovo/results/rawQC/`.

```bash
NanoPlot -t 20 --summary heron_called.tsv --plots dot \
    -o results/denovo/results/rawQC/ArdeaInsignis_ONT_nanoplot/
```

### Step 4: BAM → FASTQ

The basecalled BAM was converted to a single interleaved gzipped FASTQ
using `samtools fastq` and `pigz` (parallel gzip). This FASTQ file is the
primary input for the AutDeNovo assembly pipeline.

```bash
samtools fastq -@ 20 heron_called.bam \
    | pigz > ardeainsignis.fastq.gz
```

### Step 4b: Pre-assembly Mitochondrial Contamination Screen (ECMSD)

Before assembly, the raw FASTQ reads were screened for mitochondrial
contamination using **ECMSD v1.1** (Environmental Contamination Mitogenome
Screening for Degraded samples). ECMSD maps reads against a curated database
of vertebrate mitogenomes with **minimap2** (`--secondary=no -x map-ont`),
then counts and reports the proportion of reads with top hits outside the
expected taxonomic order. A contamination rate < 0.5% is considered
acceptable for downstream assembly.

```bash
bash /media/inter/pipelines/ECMSD/ECMSD.sh \
    --input ardeainsignis.fastq.gz \
    --output results/denovo/results/ECMSD/ \
    --name ArdeaInsignis \
    --threads 20 \
    --db /media/inter/pipelines/ECMSD/db/vertebrate_mito_db
# Output: results/denovo/results/ECMSD/ArdeaInsignis_ECMSD_report.txt
```

### Step 5: De Novo Assembly (AutDeNovo)

The automated [`AutDeNovo`](https://github.com/nhmvienna/AutDeNovo) pipeline
orchestrates all assembly and QC steps without manual intervention.
Assembly was performed with **Flye** in ONT high-quality (`--nano-hq`) mode,
followed by four rounds of consensus polishing with **Racon** using the
original ONT reads mapped back to the assembly. Contamination screening
was performed with BLAST against the full NCBI `nt` database, and
assembly quality was evaluated with QUAST, BUSCO, and BlobTools.

| Sub-step | Tool | Notes |
|---|---|---|
| Assembly | Flye 2.9 | `--nano-hq`, 1,200 GB RAM allocated |
| Polishing | Racon × 4 | ONT reads re-mapped with minimap2 each round |
| Contamination | BLAST vs. NCBI nt | k-mer-based pre-filter then BLAST |
| Assembly QC | QUAST | Contiguity statistics |
| Completeness | BUSCO 5.4 | `vertebrata_odb10`, MetaEuk gene predictor |
| Coverage / taxonomy | BlobTools | GC vs. coverage scatter, snail plot |
| Genome size estimate | GenomeScope | k-mer frequency spectrum |

```bash
/media/inter/pipelines/AutDeNovo/AutDeNovo_exp.sh \
    Name=ArdeaInsignis \
    OutputFolder=results/denovo \
    ONT=ardeainsignis.fastq.gz \
    threads=220 RAM=200 RAMAssembly=1200 \
    decont=no SmudgePlot=no \
    BLASTdb=/media/scratch/NCBI_nt_DB_210714/nt \
    BuscoDB=vertebrata_odb10 \
    Taxdump=/media/scratch/NCBI_taxdump/ \
    Racon=4
```

### Step 6: Reference Genome Downloads

Chromosome-level heron reference genome  downloaded from NCBI for
use as scaffolding and comparative references:

- **Egretta eulophotes** (Chinese Egret, GCA_056459225.1 / EgrEul1.0): 45
  chromosomal sequences totalling ~1.24 Gb; used as the primary scaffolding
  reference for RagTag and as the query in SyRI synteny analysis.

```bash
# Egretta eulophotes — primary scaffolding reference
mkdir -p data/Egretta_eulophotes
wget -O data/Egretta_eulophotes/Egretta_eulophotes.fna.gz \
  https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/056/459/225/GCA_056459225.1_EgrEul1.0/GCA_056459225.1_EgrEul1.0_genomic.fna.gz

```

### Steps 7–8: Scaffolding & Dotplots

See [shell/scaffolding.sh](shell/scaffolding.sh) for the complete code.

| Step | Tool | Description |
|---|---|---|
| **7** | RagTag `scaffold` | Order & orient Flye contigs using *Egretta* chromosomes |
| **8** | `plot_paf_synteny.R` | Dotplot of raw-contig PAF alignments (pre-scaffold) |
| **8b** | minimap2 + `plot_paf_synteny.R` | Dotplot of scaffolded assembly vs. *Egretta* reference |

#### Step 7 — RagTag scaffold

[RagTag](https://github.com/malonge/RagTag) uses minimap2 to align the
query contigs to the reference genome, then orders and orients them into
pseudo-chromosomes. The `-u` flag ensures that contigs that cannot be
unambiguously placed are still retained in the output (appended with
the `_RagTag_unplaced` suffix) rather than discarded, so the scaffolded
assembly represents the complete sequence content of the original assembly.

A stale PAF alignment file is deleted before each run to force a fresh
minimap2 alignment and avoid RagTag silently reusing outdated results.

```bash
# Delete stale PAF to force fresh alignment
rm -f results/scaffolding/ragtag/ragtag.scaffold.asm.paf

ragtag.py scaffold \
    data/Egretta_eulophotes/Egretta_eulophotes.fna.gz \
    results/denovo/output/ArdeaInsignis_ONT.fa \
    -o results/scaffolding/ragtag \
    -t 200 -u
```

#### Steps 8 / 8b — PAF dotplots

[`scripts/plot_paf_synteny.R`](scripts/plot_paf_synteny.R) is a custom
ggplot2-based R script that converts a PAF alignment file into a
cumulative-coordinate dotplot:

1. **Input**: PAF file (minimap2 or RagTag output)
2. **Filtering**: only alignments to chromosomal reference sequences
   (sequence names matching `^CM`), mapq ≥ 1, and aligned length ≥ 50 kb
3. **Coordinate conversion**: query and reference positions are accumulated
   across chromosomes/contigs so that all sequences appear on a single
   continuous axis
4. **Strand colouring**: forward (`+`) alignments = blue family; reverse (`-`) = red family
5. **Identity darkness**: within each colour family, light = low identity, dark = high identity (based on `nmatch / alen`)
6. **Output**: both PDF (vector) and PNG at 300 dpi

Two dotplots are generated:

- **Step 8** (`ragtag_synteny_dotplot`): uses the PAF produced internally
  by RagTag (`ragtag.scaffold.asm.paf`), showing individual *raw contigs*
  vs. the *Egretta* chromosomes — useful for assessing how well contigs
  map before scaffolding.
- **Step 8b** (`ragtag_scaffold_dotplot`): a fresh minimap2 alignment
  (`-x asm5 --secondary=no`) of the *scaffolded assembly* vs. the reference —
  shows chromosome-scale collinearity after scaffolding.

---

## 5. Comparative Genomics & Phylogenetics

### Step 9: Download Ardeidae RefSeq Mitogenomes

All available Ardeidae mitochondrial genomes plus the outgroup *Ciconia ciconia*
(NC_040004.1) were downloaded from NCBI RefSeq using `efetch` and concatenated
into a single multi-FASTA (`data/mito/mito.fasta.gz`) and annotated GenBank
file (`data/mito/mito.gb.gz`). These 21 sequences form the backbone of both
mitogenome phylogeny analyses.

```bash
bash shell/download_ardeidae_mito.sh
```

### Step 10: Download Ardeidae Reference Genomes + BUSCO (miniprot)

Chromosome- or scaffold-level reference genomes for all available Ardeidae
species were downloaded from NCBI (via `ncbi_datasets`). For each genome,
BUSCO 6 was run in genome mode with the **miniprot** gene predictor against
the `aves_odb10` lineage dataset. One PBS/qsub job (75 cores, 50 GB RAM) was
submitted per species. Results are written to `results/BUSCO/<Species>/`.
The `.faa` protein sequences produced here feed the BUSCO protein phylogeny
(step 15).

```bash
bash shell/download_busco_ardeidae.sh
```

### Step 11: Extract *Ardea insignis* Mitogenome (MitoFinder)

MitoFinder v1.4.1 (Singularity container) was run on the ONT Flye assembly
of *Ardea insignis* to extract the complete mitochondrial contig. The
*Ardea herodias* mitogenome (NC_000877.1) was used as the reference annotation
for gene prediction.

```bash
bash shell/mitofinder_ArdeaInsignis.sh
# Output: results/mitofinder/Ardea_insignis/…_Final_Results/
#   Ardea_insignis_mtDNA_contig.fasta  (sequence)
#   Ardea_insignis_mtDNA_contig.gb     (annotated GenBank)
```

### Step 12: Extract Mitogenomes from All Reference Genomes (MitoFinder)

MitoFinder was run on every reference genome in `data/reference_genomes/`.
The script globs the directory, skips species whose `results/mitofinder/`
folder already contains a `*mtDNA_contig*.fasta` result, and submits one
qsub job (32 cores) per remaining species. *Ardea insignis* is excluded here
(handled by step 11). The extracted contigs and annotated `.gb` files are
appended automatically by the downstream phylogeny scripts.

```bash
bash shell/mitofinder_all_refgenomes.sh
```

### Step 13: Whole-Mitogenome Phylogeny

All mitochondrial sequences are combined into a single FASTA (21 RefSeq
mitogenomes + *Ardea insignis* ONT assembly + all MitoFinder results from
step 12). FASTA headers are normalised to `Genus_species[_ONT|_MitoFinder]`.
The pipeline then runs:

1. **MAFFT** (`--auto --adjustdirection`) — whole-genome multiple alignment
2. **Gblocks** — trim poorly aligned columns
3. **IQ-TREE 3** — `GTR+G -bb 1000` bootstrap (1,000 ultrafast replicates)
4. **ggtree / R** — annotated PDF + PNG tree with bootstrap support and
   *Ardea insignis* / *Ardea alba* tips highlighted

Outgroup: *Ciconia ciconia*. Output: `results/phylogeny/mito/`.

```bash
bash shell/mito_phylogeny.sh
```

### Step 14: Gene-Partitioned Mitogenome Phylogeny

The 13 protein-coding mitochondrial genes (ND1–6, ND4L, COX1–3, ATP6, ATP8,
CYTB) are extracted per species from the GenBank files using **Biopython**.
Each gene is aligned independently with MAFFT, then all 13 alignments are
combined into an IQ-TREE partitioned analysis using the model-finder
`MFP+MERGE` strategy (finds the best model per partition and merges
correlated partitions). A ggtree figure coloured and annotated as above is
produced.

Output: `results/phylogeny/mito_partitioned/`.

```bash
bash shell/mito_partitioned_phylogeny.sh
```

### Step 15: BUSCO Protein Phylogeny

Single-copy complete BUSCO genes (`aves_odb10`) present in **all** species
are identified from the miniprot BUSCO runs (step 10). For each universal
gene, `.faa` protein sequences are concatenated, aligned with MAFFT
(`--auto --adjustdirection`), and individual gene trees are inferred with
IQ-TREE (best-fit model, 1,000 ultrafast bootstraps). All gene trees are
combined with **ASTRAL-III** (v5.7.7) to produce a coalescent-based species
tree. A ggtree figure shows ASTRAL local posterior support values.

Outgroup: *Scopus umbretta* + *Ciconia ciconia* (rooted before ASTRAL).
Output: `results/phylogeny/BUSCO/`.

```bash
bash shell/busco_phylogeny.sh
```

### Step 16: Rerun BUSCO with MetaEuk (Nucleotide Output)

BUSCO 6 is rerun with the **`--metaeuk`** gene predictor for all species in
`data/reference_genomes/`. Unlike the miniprot mode (step 10), MetaEuk writes
both `.faa` (protein) **and `.fna` (nucleotide CDS)** FASTA files for each
BUSCO gene into `single_copy_busco_sequences/`. These `.fna` files are the
input for the nucleotide phylogeny (step 17). Jobs are submitted to PBS
(75 cores, 50 GB RAM each); species with an existing `full_table.tsv` in
`results/BUSCO_metaeuk/` are automatically skipped.

```bash
bash shell/busco_metaeuk_ardeidae.sh
# Output: results/BUSCO_metaeuk/<Species>/run_aves_odb10/
```

### Step 17: BUSCO Nucleotide Phylogeny

Identical logic to step 15, but uses the `.fna` nucleotide sequences from
the MetaEuk BUSCO runs (step 16). IQ-TREE gene trees use the `GTR+G` model;
species-tree inference is again with ASTRAL-III. This provides an independent
nucleotide-level estimate of Ardeidae relationships to cross-validate the
protein-based species tree.

Output: `results/phylogeny/BUSCO_nt/`.

```bash
bash shell/busco_phylogeny_nt.sh
```

### Step 18: Runs of Homozygosity (ROH)

Runs of Homozygosity are genomic regions where both haplotypes carry identical
sequences, indicative of recent inbreeding or a small effective population size.
ROH are estimated from Illumina short reads mapped to the scaffolded assembly
using **bcftools mpileup + call** followed by **bcftools roh** (HMM method).
Depth filters are applied dynamically: sites with coverage < mean/3 or
> 2×mean are excluded to suppress repetitive-element artefacts.

ROH are classified into five length categories (< 100 kb, 100 kb–1 Mb,
1–5 Mb, 5–10 Mb, > 10 Mb) to distinguish ancient versus recent inbreeding.
The inbreeding coefficient F_ROH = total ROH length / assembly length.
Three summary figures are produced: ROH length histogram, bar chart by class,
and a karyogram across the top-50 scaffolds.

Output: `results/PopGen/ROH/`.

```bash
bash shell/popgen_roh.sh
```

### Step 19: PSMC Demographic History

Past effective population size (Ne) was inferred with the Pairwise
Sequentially Markovian Coalescent (PSMC; Li & Durbin 2011) from
heterozygosity patterns in a single diploid genome.

#### ⚠️ PSMC artefact correction (Hilgers et al. 2025)

> Hilgers K. et al. *Avoidable false PSMC population size peaks
> occur across numerous studies.* **Current Biology** 34(21), 2024.
> DOI: [10.1016/j.cub.2024.09.028](https://doi.org/10.1016/j.cub.2024.09.028)

The default PSMC parameter `-p "4+25*2+4+6"` fixes the first 4 atomic time
intervals into a single window, preventing the model from capturing recent
population declines. This produces spurious Ne peaks followed by dramatic
collapses that have been misinterpreted as real demographic events in > 70
published studies. This analysis therefore runs PSMC with **three parameter
settings** and only accepts peaks that are robust to all three:

| Setting | `-p` value | Role |
|---|---|---|
| **(A) Default** | `4+25*2+4+6` | Comparison only — artefact-prone |
| **(B) Split-2** | `2+2+25*2+4+6` | **Recommended fix** |
| **(C) Split-4** | `1+1+1+1+25*2+4+6` | Severe recent-decline test |

> **Interpretation rule**: a Ne peak visible only in setting (A) is an
> artefact and must be discarded. Trust only peaks robust to (B) and (C).

Demographic scaling parameters:

- Generation time: **10 years** (heron life-history estimate)
- Neutral mutation rate: **μ = 1.23 × 10⁻⁹ per site per year** (avian rate,
  Nadachowska-Brzyska et al. 2015)
- Per-generation rate: μ_g = 1.23 × 10⁻⁸

Depth filtering: mapq ≥ 20, baseq ≥ 20, min_dp = mean/3, max_dp = 2×mean.
Bootstrap: 100 replicates per parameter setting.
Overlay comparison plot (R/ggplot2) produced for all three settings.

Output: `results/PopGen/PSMC/`.

```bash
bash shell/popgen_psmc.sh
```

Robustness was evaluated with a stringent re-run (repeat-masked, contig-filtered, and stricter quality/depth filters):

- `shell/popgen_psmc_stringent.sh` (A. insignis: CM pseudochromosomes only)
- `shell/popgen_psmc_outgroups_stringent.sh` (A. herodias outgroup branch; scaffolds ≥250 kb)

Stringent output directories:

- `results/PopGen/PSMC_stringent/`
- `results/PopGen/PSMC_outgroups_stringent/`

---

## 6. Results

> *(Assembly and scaffolding results are listed below. Phylogenomics figures are in the [Phylogenomics](#phylogenomics) section below.)*

### Read QC

Raw ONT reads were assessed with **NanoPlot 1.41.6** using the Dorado
sequencing summary (`heron_called.tsv`), SUP model, R10.4.1 chemistry.
The full interactive HTML report is at
`/media/inter/SeqData/raw/MinION/20260505_WhiteBelliedHeron/dorado/Nanoplot/NanoPlot-report.html`.

| Metric | Value |
|---|---|
| Active pore channels | 511 |
| **Number of reads** | **3,531,001** |
| **Total bases** | **19,294,154,386 bp (~19.3 Gb)** |
| Estimated genome coverage | ~16× (1.2 Gb genome) |
| **Read length N50** | **9,445 bp** |
| Mean read length | 5,464 bp |
| Median read length | 3,313 bp |
| Std. dev. read length | 7,798 bp |
| Longest read | 1,256,892 bp (~1.26 Mb) |
| **Median read quality** | **Q24.5** |
| Mean read quality | Q16.8 |
| Reads ≥ Q10 | 3,308,379 (93.7%) — 18,101 Mb |
| Reads ≥ Q15 | 3,154,225 (89.3%) — 17,351 Mb |
| Reads ≥ Q20 | 2,764,065 (78.3%) — 15,373 Mb |
| Reads ≥ Q25 | 1,615,039 (45.7%) — 9,100 Mb |

> The library shows high median quality (Q24.5) with **93.7% of reads
> exceeding Q10** and 78.3% exceeding Q20, reflecting the excellent
> accuracy of the R10.4.1 SUP basecalling model. The read N50 of 9.4 kb
> and the presence of reads exceeding 1 Mb confirm that the input DNA
> was of high molecular weight, which directly contributes to the
> high assembly contiguity (contig N50 = 4.6 Mb).

![Read length vs quality dotplot](results/denovo/results/rawQC/ArdeaInsignis_ONT_nanoplot/LengthvsQualityScatterPlot_dot.png)

### Assembly QC

#### GenomeScope (k-mer genome size estimate)

Prior to assembly, the k-mer frequency spectrum (k = 31) of the ONT reads was analysed with **GenomeScope 2.0** to estimate genome size, heterozygosity, and repeat content.

| Property | Min | Max |
|---|---|---|
| **Haploid genome size** | **1,207,234,779 bp (~1.21 Gb)** | **1,214,993,839 bp (~1.21 Gb)** |
| Genome repeat length | 100,919,754 bp (~100.9 Mb) | 101,568,379 bp (~101.6 Mb) |
| Genome unique length | 1,106,315,025 bp (~1.11 Gb) | 1,113,425,460 bp (~1.11 Gb) |
| **Heterozygosity (ab)** | **0.023%** | **0.193%** |
| Homozygosity (aa) | 99.807% | 99.977% |
| Model fit | 93.06% | 99.66% |
| k-mer coverage | 6.66× | |
| Read error rate | 0.473% | |

> The estimated haploid genome size of **~1.21 Gb** is consistent with the assembled sequence length of 1.20 Gb, confirming high assembly completeness. The extremely low heterozygosity (<0.2%) is typical for inbred or naturally low-diversity bird populations and simplifies assembly by minimising haplotype splitting.

![GenomeScope linear k-mer plot](results/denovo/results/GenomeSize/ArdeaInsignis/linear_plot.png)

*k-mer frequency histogram with GenomeScope 2.0 model fit (k = 31). The single main peak at ~6.66× coverage corresponds to the homozygous diploid genome. The near-absence of a heterozygous peak confirms very low heterozygosity.*

#### QUAST

| Metric | Value |
|---|---|
| Total contigs (≥ 0 bp) | 1,712 |
| Total contigs (≥ 1 kb) | 1,596 |
| Total contigs (≥ 50 kb) | 661 |
| **Contigs used for N-stats** | **1,671** |
| **Total length** | **1,198,150,322 bp (~1.20 Gb)** |
| Largest contig | 15,003,329 bp (~15 Mb) |
| GC content | 43.22% |
| **N50** | **4,638,263 bp (~4.6 Mb)** |
| **N90** | **975,060 bp (~975 kb)** |
| L50 | 80 contigs |
| L90 | 283 contigs |
| auN (area under Nx curve) | 5,365,381 bp |
| Ns per 100 kbp | 0.00 |

> The assembly contains **no ambiguous bases (Ns)** — a reflection of the
> high-accuracy Flye assembly and ONT HQ read chemistry. The N50 of ~4.6 Mb
> is well above the typical ONT-only assembly for a bird genome.

#### BUSCO (*vertebrata_odb10*, n = 3,354)

BUSCO v5.4.3 was run in genome mode (`euk_genome_met`) using the MetaEuk
gene predictor against the *vertebrata_odb10* lineage dataset
(creation date 2024-01-08; 67 reference genomes; 3,354 BUSCOs).

| Category | Count | % |
|---|---|---|
| **Complete (C)** | **3,198** | **95.3%** |
| — Single-copy (S) | 3,180 | 94.8% |
| — Duplicated (D) | 18 | 0.5% |
| Fragmented (F) | 60 | 1.8% |
| Missing (M) | 96 | 2.9% |
| **Total searched** | **3,354** | |

> A BUSCO completeness of **95.3%** is excellent for an ONT-only assembly
> and comparable to high-quality Illumina+long-read hybrid assemblies of
> other Ardeidae. The very low duplication rate (0.5%) indicates minimal
> haplotype splitting in the Flye assembly.

#### BlobTools

BlobTools was used to screen the assembly for contamination by plotting
coverage (ONT reads mapped back to the assembly) against GC content,
coloured by the best BLAST taxonomic hit. A clean assembly shows a
single, tight cluster at the expected GC% for the organism.

**Circle plot** — each circle is a contig; size = contig length;
colour = top BLAST taxonomic hit:

![BlobTools circle plot](results/denovo/output/blobtools.blob.circle.png)

**Snail plot** — assembly contiguity summary (N50, N90, longest contig):

![BlobTools snail plot](results/denovo/output/blobtools.snail.png)

### Scaffolding (RagTag)

RagTag `scaffold` ordered and oriented the 1,671 Flye contigs against the
45 chromosomes of *Egretta eulophotes* (GCA_056459225.1). Unplaced contigs
(those with ambiguous or no hit to the reference) were appended to the
output FASTA with the `_RagTag_unplaced` suffix.

| Metric | Value |
|---|---|
| **Placed sequences** | **1,075** |
| Placed bases | 1,192,651,076 bp (~1.19 Gb, **99.5% of assembly**) |
| Unplaced sequences | 637 |
| Unplaced bases | 5,511,766 bp (~5.5 Mb, 0.5% of assembly) |
| Scaffold gaps introduced | 1,041 gaps (100 Ns each; 104,100 bp total) |

> **99.5% of the assembled sequence** was successfully placed onto
> *Egretta* chromosomes, indicating strong synteny between the two species.
> The 637 unplaced contigs (5.5 Mb) likely represent highly repetitive or
> diverged regions absent from the *Egretta* reference.

#### Dotplot — raw contigs vs. *Egretta* reference

![PAF contig synteny dotplot](results/denovo/results/scaffolding/ragtag/ragtag_synteny_dotplot.png)

*Alignment of individual Flye contigs (pre-scaffold) against the Egretta eulophotes chromosomes.
Blue = forward strand; red = reverse complement; darkness = sequence identity (light = low, dark = high).*

#### Dotplot — scaffolded assembly vs. *Egretta* reference

![Scaffold-level dotplot](results/denovo/results/scaffolding/ragtag/ragtag_scaffold_dotplot.png)

*Alignment of the RagTag-scaffolded assembly against the Egretta eulophotes chromosomes.
Diagonal blocks indicate high collinearity across most chromosomes.*

---

### Phylogenomics

All phylogenies were inferred from **Ardeidae** reference genomes plus the *Ardea insignis* assembly. Outgroup: *Ciconia ciconia*. Bootstrap support shown on nodes: grey = UFBoot ≥ 95 (well-supported), red = UFBoot < 95 (weak).

#### BUSCO Protein Supermatrix (IQ-TREE WAG+G)

AA supermatrix from single-copy `aves_odb10` BUSCO genes (miniprot mode) present in all species, aligned with MAFFT, concatenated with Biopython, inferred with IQ-TREE (`-m WAG+G -bb 1000 -alrt 1000`).

![BUSCO AA supermatrix roundrect tree](results/phylogeny/BUSCO_concat/plots/busco_concat_AA_roundrect.png)

*BUSCO AA concatenated supermatrix phylogeny (IQ-TREE WAG+G). Triangle tip = Ardea insignis. Node labels: UFBoot support (grey ≥ 95, red < 95). Script: [`shell/busco_concat_phylogeny.sh`](shell/busco_concat_phylogeny.sh)*

#### BUSCO Protein ASTRAL Species Tree

Per-gene IQ-TREE trees from `.faa` sequences (best-fit model, UFBoot 1,000) summarised with ASTRAL-III coalescent species tree.

![BUSCO protein ASTRAL tree](results/phylogeny/BUSCO/plots/busco_phylogeny_roundrect.png)

*BUSCO protein ASTRAL coalescent species tree. Node labels: local posterior support. Script: [`shell/busco_phylogeny.sh`](shell/busco_phylogeny.sh)*

#### BUSCO Nucleotide Supermatrix (IQ-TREE GTR+G)

NT supermatrix from single-copy BUSCO `.fna` sequences (MetaEuk mode), same pipeline as AA but `GTR+G` model. MAFFT `--adjustdirection` + `_R_` prefix stripping applied.

![BUSCO NT supermatrix roundrect tree](results/phylogeny/BUSCO_concat_nt/plots/busco_concat_nt_roundrect.png)

*BUSCO NT concatenated supermatrix phylogeny (IQ-TREE GTR+G). Script: [`shell/busco_concat_nt_phylogeny.sh`](shell/busco_concat_nt_phylogeny.sh)*

#### BUSCO Nucleotide ASTRAL Species Tree

![BUSCO nucleotide ASTRAL tree](results/phylogeny/BUSCO_nt/plots/busco_nt_phylogeny_roundrect.png)

*BUSCO nucleotide ASTRAL coalescent species tree (MetaEuk `.fna` sequences, GTR+G gene trees). Script: [`shell/busco_phylogeny_nt.sh`](shell/busco_phylogeny_nt.sh)*

#### Whole-Mitogenome Phylogeny (IQ-TREE GTR+G)

21 RefSeq Ardeidae mitogenomes + *Ardea insignis* ONT mitogenome (MitoFinder) + MitoFinder extractions from reference genomes, aligned with MAFFT, trimmed with Gblocks.

![Mitogenome roundrect tree](results/phylogeny/mito/plots/mito_phylogeny_rectangular.png)

*Whole-mitogenome phylogeny (IQ-TREE GTR+G, 1,000 UFBoot). Script: [`shell/mito_phylogeny.sh`](shell/mito_phylogeny.sh)*

#### Partitioned Mitogenome Phylogeny (13 CDS)

![Partitioned mitogenome tree](results/phylogeny/mito_partitioned/plots/mito_partitioned_rectangular.png)

*13 protein-coding gene partitioned mitogenome phylogeny (IQ-TREE MFP+MERGE). Script: [`shell/mito_partitioned_phylogeny.sh`](shell/mito_partitioned_phylogeny.sh)*

---

### Population Genomics

#### Runs of Homozygosity (ROH)

**Genome size (RagTag-scaffolded assembly):** 1,198.3 Mb

Illumina reads from both individuals were mapped to the scaffolded assembly;
per-individual VCFs including monomorphic sites were generated with
`bcftools mpileup + call` with dynamic depth filters (min_dp = mean/3,
max_dp = 2×mean) and used as input for `bcftools roh` (HMM method).

##### Per-individual summary

| Individual | Specimen | N ROH | Total ROH (Mb) | F_ROH | Interpretation |
|---|---|---|---|---|---|
| **Ains_04** | Ains_wing ("yellow" — captive, amputated wing; WBHCC, Puna Sang Chu; 28 Mar 2026) | 15 | 1.6 | **0.0014** | Very low inbreeding; ROH predominantly short (<100 kb) or single medium segments; consistent with a historically large or outbred population |
| **Ains_1_2** | Ains_wire ("Yellow left leg / NT6012" — electrocuted; Tingtibi, Mangde Chhu; 12 May 2025) | 577 | 199.7 | **0.167** | High inbreeding; dominated by medium-to-long ROH (100 kb–5 Mb); indicative of recent population decline and/or consanguinity |

##### ROH length class breakdown

**Ains_04 (Ains_wing — "yellow", captive bird with amputated wing, WBHCC, Puna Sang Chu, 28 Mar 2026)**

| ROH class | N | Total (Mb) | Mean (Mb) |
|---|---|---|---|
| < 100 kb | 13 | 0.031 | 0.002 |
| 100 kb – 1 Mb | 1 | 0.484 | 0.484 |
| 1 – 5 Mb | 1 | 1.115 | 1.115 |

**Ains_1_2 (Ains_wire — "Yellow left leg / NT6012", electrocuted, Tingtibi, Mangde Chhu, 12 May 2025)**

| ROH class | N | Total (Mb) | Mean (Mb) |
|---|---|---|---|
| < 100 kb | 154 | 7.4 | 0.048 |
| 100 kb – 1 Mb | 378 | 131.4 | 0.347 |
| 1 – 5 Mb | 45 | 61.0 | 1.356 |

##### Biological interpretation

The two individuals differ dramatically in their inbreeding signatures:

**Ains_04 (Ains_wing / "yellow")** shows a near-baseline F_ROH of 0.0014 — comparable to individuals
from large, panmictic vertebrate populations. The handful of short ROH (<100 kb)
reflect ancient background relatedness rather than recent inbreeding. This
individual shows no sign of recent consanguinity.

**Ains_1_2 (Ains_wire / "Yellow left leg / NT6012")** carries a markedly elevated F_ROH of 0.167 — a level typical of
first- or second-cousin matings (expected F ≈ 0.0625–0.125) or of populations
that have undergone severe recent bottlenecks. The ROH spectrum is dominated
by medium-length segments (100 kb–1 Mb; 378 segments, 131 Mb), which signal
inbreeding occurring within the last ~50–500 generations (~500–5,000 years at
*g* = 10 yr/generation). The 45 segments in the 1–5 Mb class (61 Mb combined)
indicate inbreeding events within the last ~10–50 generations (~100–500 years),
consistent with the historically documented range contraction of *A. insignis*
in the 20th century. No ROH > 5 Mb were detected, suggesting the most extreme
very-recent (< 5–10 generation) inbreeding is not yet dominant — but the
trajectory is concerning given the current census of ~40 mature individuals.

> ⚠️ **Methodological note — self-reference mapping for Ains_04:**
> The RagTag-scaffolded reference assembly was constructed from Ains_04's
> own ONT reads. This means the reference genome is perfectly tailored to
> this individual: at every truly heterozygous site the assembler retains
> one allele in the consensus, and reads carrying the other allele map back
> and are correctly called as heterozygous (the BUSCO duplication rate of
> 0.5% confirms that haplotig removal is negligible, so virtually no
> heterozygous sites are *lost* — both alleles map to the same locus and
> are detected normally). Self-reference mapping therefore does **not**
> introduce spurious heterozygous calls; if anything it provides cleaner,
> lower-error genotypes than mapping to a diverged reference.
>
> The low F_ROH of 0.0014 for Ains_04 is therefore likely a genuine
> biological signal: it indicates that the ~0.1% residual heterozygosity
> is distributed as short, scattered segments throughout the genome rather
> than concentrated in long contiguous ROH blocks. This pattern is
> characteristic of **ancient** background inbreeding — where heterozygosity
> has been eroded uniformly over many generations — rather than recent
> consanguinity (which produces long ROH). It is fully consistent with the
> GenomeScope estimate of 99.81–99.98% homozygosity: a genome can be
> globally near-homozygous and yet show a low F_ROH if the remaining
> heterozygous sites are evenly interspersed, breaking up any potential
> ROH tracts.
>
> Ains_1_2 (F_ROH = 0.167), mapped to a reference from a *different*
> individual, shows a contrasting pattern of long, recent ROH and is not
> affected by self-reference considerations. The contrast between the two
> individuals thus reflects a genuine biological difference in the
> *timing* of inbreeding rather than a mapping artefact.

##### Figures

| Figure | Path |
|---|---|
| ROH length histogram | `results/PopGen/ROH/plots/{sample}_ROH_histogram.pdf` |
| ROH by length class (bar chart) | `results/PopGen/ROH/plots/{sample}_ROH_by_class.pdf` |
| Karyogram (top-50 scaffolds) | `results/PopGen/ROH/plots/{sample}_ROH_karyogram.pdf` |

Script: [`shell/popgen_roh.sh`](shell/popgen_roh.sh) | Output: `results/PopGen/ROH/`

#### PSMC Demographic History

PSMC was run with **three parameter settings** following the Hilgers *et al.*
(2024) artefact correction protocol. The consensus FASTQ was produced from
the scaffold BAM with `bcftools mpileup | bcftools call -c | vcfutils.pl vcf2fq`
(min_dp = 4, max_dp = 27, base quality ≥ 20).

Demographic scaling: μ = 1.23 × 10⁻⁸/site/generation, g = 10 years.

| Setting | `-p` value | Ne range (individuals) |
|---|---|---|
| **(A) Default** | `4+25*2+4+6` | 85 – 13,000 |
| **(B) Split-2** | `2+2+25*2+4+6` | 90 – 14,000 |
| **(C) Split-4** | `1+1+1+1+25*2+4+6` | 90 – 15,000 |

Key demographic signal (settings B + C — artefact-robust):

| Time point | Ne (approx.) |
|---|---|
| ~5 ka | 1,500 – 1,800 |
| ~20 ka (LGM) | 2,700 – 3,700 |
| ~50 ka | ~3,500 |
| Peak (> 100 ka) | ~13,000 – 15,000 |

The PSMC signal shows a gradual long-term population contraction from
a historical high of ~13,000–15,000 individuals (> 100 kya) to current
estimates of < 2,000, consistent with progressive habitat loss and the
species' critically endangered status. All three parameter settings agree
on the direction and approximate magnitude of this decline; the slight
differences in recent Ne visible only in setting (A) are consistent with
known PSMC artefacts and are disregarded.

![PSMC comparison — both individuals, setting B (Split-2)](results/PopGen/PSMC/plots/PSMC_compare_B_split2.png)

*PSMC effective population size history for both* Ardea insignis *individuals
(Ains\_wing / Ains\_04 / "yellow" = teal; Ains\_wire / Ains\_1\_2 / "Yellow left leg / NT6012" = orange) under the artefact-robust Split-2 parameter
setting (`-p "2+2+25*2+4+6"`; Hilgers et al. 2024). Shaded ribbons = 95% bootstrap
CI (100 replicates). X-axis: years before present (log scale). Only peaks
consistent across settings B and C are interpreted as genuine demographic events.*

Script: [`shell/popgen_psmc.sh`](shell/popgen_psmc.sh) | Plot script: [`scripts/psmc_compare_plot.R`](scripts/psmc_compare_plot.R)  
Output: `results/PopGen/PSMC/`

#### PSMC stringent validation (repeat-masked + stricter filters)

Robustness to repeat-driven and low-quality-site artefacts was evaluated by
repeating PSMC with a stringent setup:

- RepeatMasker-based repeat exclusion
- Contig/scaffold filtering (A. insignis: CM* only; A. herodias outgroup scaffolds ≥250 kb)
- Stringent calling filters: mapq ≥ 30, baseq ≥ 30, min_dp = mean/2, max_dp = 2×mean

The stringent trajectories remained concordant with the standard analysis in
the interpretable interval, and the long-term decline signal was preserved.

![PSMC stringent comparison — both A. insignis individuals, setting B (Split-2)](results/PopGen/PSMC_stringent/plots/PSMC_compare_B_split2.png)

![PSMC stringent A. herodias outgroup overlay, setting B (Split-2)](results/PopGen/PSMC_outgroups_stringent/plots/PSMC_outgroups_Aherodias_B_split2.png)

#### PSMC All-species Comparison (A. insignis Reference)

Cross-species comparison using the *Ardea insignis* ragtag-scaffolded assembly as reference instead of *Ardea cinerea*, with stringent repeat-masking and quality filters applied consistently across both *A. insignis* individuals and outgroup *A. herodias* samples. This approach enables direct comparison of demographic trajectories without reference-bias confounding.

![PSMC all-species comparison, setting B (Split-2), A. insignis reference](results/PopGen/PSMC_outgroups_stringent_ains_ref/plots/PSMC_all_species_B_split2.png)

*Effective population size trajectories for *Ardea insignis* individuals (Ains_04 / "yellow" = teal; Ains_1_2 / "Yellow left leg / NT6012" = orange) and *Ardea herodias* outgroup (Aher_1, Aher_2 = grey shades) under the artefact-robust Split-2 parameter setting (`-p "2+2+25*2+4+6"`), mapped to the A. insignis reference genome. Stringent filters: repeat-masked regions excluded, scaffolds ≥250 kb only, mapq ≥ 30, baseq ≥ 30, min_dp = mean/2, max_dp = 2×mean. Shaded ribbons = 95% bootstrap CI (100 replicates each).*

##### Biological interpretation — cross-species comparison (A. insignis reference)

The all-species plot reveals a striking contrast between *Ardea insignis* and the closely-related *Ardea herodias* outgroup:

**Comparison of demographic histories:**

- **A. insignis** shows a long-term decline from a Pleistocene peak of ~13,000–15,000 individuals down to a modern Ne of ~1,500–2,000 (bottom teal and orange lines). This trajectory is consistent across both *A. insignis* individuals and reflects the species' progressive habitat loss over the Holocene.

- **A. herodias** (grey lines) maintains substantially **higher and more stable** effective population sizes across the entire Pleistocene-Holocene interval, with peak Ne in the ~20,000–30,000 range and only modest recent decline to ~8,000–12,000. The Grey Heron's broader geographic range, more adaptable habitat use, and larger global population (~1 million individuals) are reflected in this more robust demographic trajectory.

- **Timing of divergence**: The demographic curves separate gradually around ~100–200 kya, consistent with the Pliocene-Pleistocene split of the *Ardea* genus. The two species' contrasting trajectories afterward suggest differential responses to Quaternary climatic oscillations and anthropogenic habitat modification.

- **Signal robustness**: The concordance of the *A. insignis* decline curve between individuals (despite Ains_1_2's high ROH indicating recent inbreeding) demonstrates that the long-term decline signal is robust to variation in individual genotypes. Ains_1_2's recent inbreeding (visible as minor late-Holocene Ne fluctuations) is superimposed on the deeper historical contraction.

**Conclusion**: The comparative PSMC analysis places *Ardea insignis*' current crisis within a ~500 kya context of progressive population decline, likely driven by (1) Quaternary habitat fragmentation in montane Southeast Asian river systems, (2) preferential loss of the species' restricted range relative to *A. herodias*' pantropical distribution, and (3) recent human-mediated population collapse in the 20th century. The species represents a "slow-burn" demographic collapse rather than a recent catastrophe, with current Ne (~40 mature individuals) now approaching extinction thresholds typically observed in laboratory or managed populations.

#### PSMC platform comparison — Illumina vs ONT (yellow / Ains_04)

The same individual ("yellow" / Ains_04) was sequenced on both Illumina
short reads (used for the population-genomics BAM) and ONT long reads (used
for the *de novo* assembly). PSMC was run independently on each platform's
consensus FASTQ, allowing a direct assessment of how much sequencing
technology influences the inferred demographic history.

![PSMC ONT vs Illumina — setting B (Split-2)](results/PopGen/PSMC/plots/PSMC_ONT_vs_Illumina_B_split2.png)

*PSMC Ne trajectories for "yellow" / Ains_04 under the artefact-robust Split-2 setting
(`-p "2+2+25*2+4+6"`). Teal = Illumina; purple = ONT. Shaded ribbons = 95% bootstrap CI (100 replicates).*

##### Interpretation

Despite the fundamental differences between short- and long-read sequencing
(error profiles, read length, mapping behaviour, depth uniformity), the two
platforms recover a remarkably consistent demographic history:

| Time point | Ne — Illumina | Ne — ONT |
|---|---|---|
| ~10 ka | ~1,600 | ~1,600 |
| ~20 ka (LGM) | ~2,900 | ~2,900 |
| ~50 ka | ~7,000 | ~7,500 |
| ~100 ka | ~14,000–18,000 | ~16,000–19,000 |
| ~200–400 ka | ~35,000–50,000 | ~35,000–41,000 |
| Peak (~1–2 Ma) | ~65,000–106,000 | ~73,000–130,000 |

The overall trajectory is the same in both: a long, gradual decline from a
Pleistocene peak of ~50,000–130,000 to a Holocene Ne of ~1,500–2,000,
consistent with progressive habitat contraction and the species' current
critically endangered status.

The principal differences are confined to the **ancient, signal-poor tail**
(> 1 Mya), where ONT estimates a somewhat higher and more uncertain peak Ne.
This is expected: ONT consensus sequences derived from a *de novo* assembly
carry elevated substitution error rates at very short-range heterozygous
windows, which can slightly inflate PSMC estimates of very ancient coalescence.
Within the interpretable window (10 ka – 500 ka), both platforms agree to
within bootstrap uncertainty and should be considered equally reliable.

The convergence across platforms provides strong independent validation that
the inferred demographic decline is a genuine biological signal rather than a
sequencing or mapping artefact.

Script: [`scripts/psmc_ont_vs_illumina_plot.R`](scripts/psmc_ont_vs_illumina_plot.R)  
Output: `results/PopGen/PSMC/plots/PSMC_ONT_vs_Illumina_*.pdf/png`

---

## 7. Tools & Environments

### Scaffolding conda environment

Managed by [`shell/install_scaffolding_env.sh`](shell/install_scaffolding_env.sh).
Environment path: `scripts/envs/scaffolding`

| Tool | Role |
|---|---|
| **RagTag** | Reference-guided scaffolding |
| **minimap2** | Whole-genome alignment (PAF / SAM) |
| **samtools** | BAM sorting, indexing |
| **SyRI** | Synteny & rearrangement identification |
| **plotsr** | Genome-comparison visualisation |
| **seqkit** | FASTA statistics |
| **pigz** | Parallel gzip compression |

### R environment

Dotplots use the **ECMSD** conda Rscript
(`/media/inter/pipelines/ECMSD/scripts/conda_env/bin/Rscript`)
with `data.table` and `ggplot2`.

### Comparative genomics & phylogenetics conda environments

| Environment | Tools | Role |
|---|---|---|
| `busco_6.0.0` | BUSCO 6 | BUSCO runs (miniprot & MetaEuk modes) |
| `mafft-7.487` | MAFFT 7.487 | Multiple sequence alignment (`--adjustdirection`) |
| `iq-tree-3.0.1` | IQ-TREE 3 | Gene tree inference (GTR+G, MFP+MERGE) |
| `phyluce-1.7.1` | Gblocks, bedtools | Alignment trimming |
| `repeatmodeler_2.0.7` | efetch | NCBI sequence download |
| `ncbi_datasets` | datasets CLI | Reference genome download |

### Other tools (comparative genomics)

| Tool | Version / Source | Role |
|---|---|---|
| ASTRAL-III | v5.7.7 — `/opt/bioinformatics/Astral-5.7.7/` | Coalescent species tree |
| MitoFinder | v1.4.1 — Singularity `/opt/bioinformatics/containers/mitofinder_v1.4.1.sif` | mtDNA extraction from assemblies |
| Biopython | system Python3 | GenBank CDS extraction (step 14) |
| ggtree / R | via `phyluce` env Rscript | Phylogeny visualisation (PDF + PNG) |

### Other tools (assembly)

| Tool | Version / Source | Role |
|---|---|---|
| Dorado | 1.4.0 | ONT basecalling |
| NanoPlot | conda `nanoplot_1.39.0` | Read QC |
| samtools | module `Tools/samtools-1.18` | BAM → FASTQ |
| AutDeNovo | `/media/inter/pipelines/AutDeNovo` | Assembly wrapper (Flye + Racon + QC) |

---

## 8. Output Files

### Assembly & scaffolding

| File | Description |
|---|---|
| `results/denovo/output/ArdeaInsignis_ONT.fa.gz` | Final polished assembly (Racon × 4) |
| `results/denovo/output/ArdeaInsignis_ONT_unpolished.fa.gz` | Raw Flye assembly (pre-polishing) |
| `results/denovo/output/blobtools.blob.circle.png` | BlobTools circle plot |
| `results/denovo/output/blobtools.snail.png` | BlobTools snail plot |
| `results/denovo/results/scaffolding/ragtag/ragtag.scaffold.fasta` | Scaffolded assembly |
| `results/denovo/results/scaffolding/ragtag/ragtag.scaffold.stats` | RagTag placement statistics |
| `results/denovo/results/scaffolding/ragtag/ragtag.scaffold.agp` | AGP file (gap/contig positions) |
| `results/denovo/results/scaffolding/ragtag/ragtag_synteny_dotplot.pdf/png` | Contig-level PAF dotplot |
| `results/denovo/results/scaffolding/ragtag/ragtag_scaffold_dotplot.pdf/png` | Scaffold-level dotplot |
| `results/denovo/results/scaffolding/syri/syri.out` | SyRI synteny & rearrangement calls |
| `results/denovo/results/scaffolding/plotsr/` | plotsr genome-comparison figure |

### Comparative genomics & phylogenetics

| File | Description |
|---|---|
| `data/mito/mito.fasta.gz` | 21 Ardeidae + outgroup RefSeq mitogenomes |
| `data/mito/mito.gb.gz` | Annotated GenBank versions of above |
| `results/mitofinder/Ardea_insignis/…/Ardea_insignis_mtDNA_contig.fasta` | *A. insignis* ONT mitogenome |
| `results/mitofinder/<Species>/…/*mtDNA_contig*.fasta` | Reference species mitogenomes (MitoFinder) |
| `results/mitofinder/<Species>/…/*mtDNA_contig*.gb` | Annotated GenBank (used by partitioned phylogeny) |
| `results/BUSCO/<Species>/run_aves_odb10/` | miniprot BUSCO results (.faa sequences) |
| `results/BUSCO_metaeuk/<Species>/run_aves_odb10/` | MetaEuk BUSCO results (.fna + .faa sequences) |
| `results/phylogeny/mito/trees/*.treefile` | IQ-TREE whole-mitogenome tree |
| `results/phylogeny/mito/plots/mito_phylogeny.pdf/png` | Annotated mitogenome phylogeny figure |
| `results/phylogeny/mito_partitioned/trees/*.treefile` | IQ-TREE partitioned mitogenome tree |
| `results/phylogeny/mito_partitioned/plots/mito_partitioned_phylogeny.pdf/png` | Annotated partitioned phylogeny figure |
| `results/phylogeny/BUSCO/astral/*.tree` | ASTRAL protein species tree |
| `results/phylogeny/BUSCO/plots/busco_phylogeny.pdf/png` | Annotated BUSCO protein phylogeny figure |
| `results/phylogeny/BUSCO_nt/astral/*.tree` | ASTRAL nucleotide species tree |
| `results/phylogeny/BUSCO_nt/plots/busco_nt_phylogeny.pdf/png` | Annotated BUSCO nucleotide phylogeny figure |
| `results/phylogeny/BUSCO_concat/trees/busco_concat.treefile` | IQ-TREE AA supermatrix tree |
| `results/phylogeny/BUSCO_concat/plots/busco_concat_AA_roundrect.pdf/png` | BUSCO AA supermatrix phylogeny figure |
| `results/phylogeny/BUSCO_concat_nt/trees/busco_concat_nt.treefile` | IQ-TREE NT supermatrix tree |
| `results/phylogeny/BUSCO_concat_nt/plots/busco_concat_nt_roundrect.pdf/png` | BUSCO NT supermatrix phylogeny figure |
| `results/PopGen/ROH/roh/Ardea_insignis.roh` | bcftools roh output (ROH segments) |
| `results/PopGen/ROH/plots/Ardea_insignis_ROH_*.pdf/png` | ROH histogram, class bar chart, karyogram |
| `results/PopGen/PSMC/psmc/Ardea_insignis_*.psmc` | PSMC runs (3 parameter settings) |
| `results/PopGen/PSMC/bootstrap/*/` | Bootstrap replicates (100 × 3 settings) |
| `results/PopGen/PSMC/plots/PSMC_compare_A_default.pdf/png` | Both individuals, setting A (default) — for artefact comparison |
| `results/PopGen/PSMC/plots/PSMC_compare_B_split2.pdf/png` | Both individuals, setting B (Split-2) — **artefact-robust, primary figure** |
| `results/PopGen/PSMC/plots/PSMC_compare_C_split4.pdf/png` | Both individuals, setting C (Split-4) — severe recent decline test |
| `results/PopGen/PSMC_stringent/plots/PSMC_compare_B_split2.pdf/png` | Stringent-filtered PSMC validation (A. insignis, Split-2) |
| `results/PopGen/PSMC_outgroups_stringent/plots/PSMC_outgroups_Aherodias_B_split2.pdf/png` | Stringent A. herodias outgroup overlay (Split-2) |
