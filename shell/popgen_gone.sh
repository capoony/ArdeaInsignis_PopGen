#!/bin/bash
###############################################################################
# GONE Demographic History — Ardea insignis
#
# Estimates past effective population size (Ne) using linkage disequilibrium
# (LD) decay across time windows.  Complements PSMC (which uses heterozygosity
# within a single diploid) with a second independent signal.
#
# Reference: Santiago et al. 2020. Recent demographic history inferred by
#            high-resolution analysis of linkage disequilibrium.
#            Mol Biol Evol 37:3642–3653. doi:10.1093/molbev/msaa169
# Software:  https://github.com/esrud/GONE
#
# ─── IMPORTANT CAVEATS ───────────────────────────────────────────────────────
# GONE is an LD-based method designed for *population samples*.  Running with
# only 2 diploid individuals (4 haplotypes) yields very noisy LD estimates and
# wide confidence intervals.  Treat results as indicative only; do not
# over-interpret fine-grained fluctuations.  Ideal sample size: ≥20 individuals.
# ─────────────────────────────────────────────────────────────────────────────
#
# Input  : results/PopGen/ROH/vcf/Ains_04.vcf.gz           (single individual)
#          results/PopGen/ROH/vcf/Ains_1_2.vcf.gz          (single individual)
# Scope  : 31 chromosome-level scaffolds (CM150887–CM150917, all with
#          RagTag assignments; restricted to these for LD reliability)
# Output : results/PopGen/GONE/
#
# Demographic scaling parameters (same as PSMC for direct comparison):
#   Generation time (g) : 10 years
#   Mutation rate (μ)   : 1.23 × 10⁻⁹ /site/year (avian clock)
#   Recombination rate  : 2.0 cM/Mb (typical avian average;
#                         cf. Singhal et al. 2015 Science; Kawakami et al.)
#
# Submit: qsub shell/popgen_gone.sh
###############################################################################

#PBS -N popgen_gone
#PBS -o /media/inter/mkapun/projects/ArdeaInsignis_PopGen/logs/popgen_gone.log
#PBS -j oe
#PBS -l select=1:ncpus=200:mem=200gb

set -euo pipefail

###############################################################################
# Paths & parameters
###############################################################################

WD="/media/inter/mkapun/projects/ArdeaInsignis_PopGen"
VCF_DIR="${WD}/results/PopGen/ROH/vcf"
OUTDIR="${WD}/results/PopGen/GONE"
GONE_TOOLS="${OUTDIR}/tools"              # GONE repo clone lives here
REF_FAI="${WD}/results/PopGen/mapping/ragtag.scaffold.bgz.fa.gz.fai"

PLINK2="/opt/anaconda3/envs/plink2/bin/plink2"
BCFTOOLS="/opt/bioinformatics/bcftools-1.16/bcftools"

THREADS=200
GENERATION_TIME=10      # years per generation
cMMb=2.0                # cM per Mb; avian average ~2 cM/Mb
                        # (Singhal et al. 2015 Science; varies 0.5–4 across bird taxa)
GONE_REPS=40            # bootstrap replicates inside GONE (default 40)
GONE_NGEN=2000          # generations to look back
GONE_NBIN=400           # time bins  (2000/400 = 5 generations per bin)
GONE_hc=0.05            # max recombination fraction analysed (default 0.05)

# Chromosomes to include: the 31 CM150887–CM150917 chromosome-level scaffolds
# These are the only RagTag-assigned chromosomes; unplaced scaffolds are excluded
# because short contigs lack sufficient LD signal and inflate noise.
N_CHR=31

###############################################################################
# Samples to run GONE on
# Combined = both individuals together (most informative for LD, though N=2)
# Individual runs kept for comparison
###############################################################################

declare -A SAMPLES=(
    ["Ains_04"]="${VCF_DIR}/Ains_04.vcf.gz"
    ["Ains_1_2"]="${VCF_DIR}/Ains_1_2.vcf.gz"
)

###############################################################################
# 0. Install GONE (clone from GitHub if not present)
###############################################################################

echo "==================================================================="
echo "GONE Demographic Analysis — Ardea insignis"
echo "Santiago et al. 2020 (doi:10.1093/molbev/msaa169)"
echo "==================================================================="
echo ""
echo "Step 0: Setting up GONE..."

mkdir -p "${GONE_TOOLS}"

if [ ! -f "${GONE_TOOLS}/Linux/script_GONE.sh" ]; then
    echo "  Cloning GONE from GitHub..."
    git clone https://github.com/esrud/GONE.git "${GONE_TOOLS}"
    chmod +x "${GONE_TOOLS}/Linux/PROGRAMMES/"*
    echo "  GONE installed to: ${GONE_TOOLS}/Linux/"
else
    echo "  GONE already present at: ${GONE_TOOLS}/Linux/"
fi

###############################################################################
# 1. Build chromosome rename map (scaffold name → integer)
#    Only the 31 CM-accession RagTag chromosomes; all other scaffolds excluded.
###############################################################################

echo ""
echo "Step 1: Building chromosome rename map..."

CHR_RENAME="${OUTDIR}/chr_rename.txt"
mkdir -p "${OUTDIR}"

grep "^CM" "${REF_FAI}" | cut -f1 | \
    awk '{print $1, NR}' > "${CHR_RENAME}"

echo "  Mapped ${N_CHR} chromosomes → integers 1–${N_CHR}"
echo "  Rename map: ${CHR_RENAME}"

# Build a comma-separated list of integer chromosome IDs for plink2 --chr filter
CHR_LIST=$(seq 1 ${N_CHR} | paste -sd ',')

###############################################################################
# 2. VCF → PLINK ped/map per sample
#    Filters applied:
#      - Biallelic SNPs only (--max-alleles 2 --min-alleles 2 --snps-only)
#      - Restrict to 31 chromosome-level scaffolds
#      - No missing genotypes (--geno 0)
#      - No MAF filter here (GONE applies MAF=0.0 internally)
#      - Max 50,000 SNPs per chromosome (GONE hard limit; plink2 thins randomly)
###############################################################################

echo ""
echo "Step 2: Converting VCF → PLINK ped/map for each sample..."

PLINK_DIR="${OUTDIR}/plink"
mkdir -p "${PLINK_DIR}"

for SAMPLE in "${!SAMPLES[@]}"; do
(
    VCF="${SAMPLES[$SAMPLE]}"
    OUT="${PLINK_DIR}/${SAMPLE}"

    if [ -f "${OUT}.ped" ] && [ -s "${OUT}.ped" ]; then
        echo "  ${SAMPLE}: PLINK files already exist — skipping"
        exit 0
    fi

    echo "  ${SAMPLE}: converting VCF..."

    # Step 2a: keep only the 31 CM* chromosome-level scaffolds (drop all
    # unplaced JBFSMF* etc. contigs), then rename CM* → integers 1–31.
    # These are two separate steps because bcftools annotate --rename-chrs
    # applies renaming before the -r region filter, so filtering by original
    # name must be done first with bcftools view.
    TMP_VCF="${PLINK_DIR}/${SAMPLE}_renamed.vcf.gz"
    REGIONS=$(awk '{print $1}' "${CHR_RENAME}" | paste -sd ',')
    ${BCFTOOLS} view \
        -r "${REGIONS}" \
        "${VCF}" | \
    ${BCFTOOLS} annotate \
        --rename-chrs "${CHR_RENAME}" \
        -O z -o "${TMP_VCF}"
    ${BCFTOOLS} index -t "${TMP_VCF}"

    # Step 2b: filter to biallelic SNPs, no missing genotypes
    # Step 2c: export classic PLINK ped/map
    ${PLINK2} \
        --vcf "${TMP_VCF}" \
        --chr-set ${N_CHR} \
        --chr ${CHR_LIST} \
        --snps-only \
        --max-alleles 2 \
        --min-alleles 2 \
        --geno 0 \
        --export ped \
        --out "${OUT}" \
        --threads 4 \
        --no-psam-pheno

    rm -f "${TMP_VCF}"

    echo "  ${SAMPLE}: ped/map written to ${OUT}.{ped,map}"
) &
done
wait   # all VCF conversions done in parallel

echo "  All PLINK conversions complete."

###############################################################################
# 3. Check SNP counts per chromosome; thin if > 50,000 (GONE hard limit)
#    plink2 thin-count is run per chromosome if needed.
###############################################################################

echo ""
echo "Step 3: Checking SNP counts per chromosome (GONE limit: 50,000)..."

for SAMPLE in "${!SAMPLES[@]}"; do
(
    MAP="${PLINK_DIR}/${SAMPLE}.map"
    if [ ! -f "${MAP}" ]; then
        echo "  ${SAMPLE}: map file missing — skipping thinning check"
        exit 0
    fi

    max_per_chr=$(awk '{cnt[$1]++} END {m=0; for(c in cnt) if(cnt[c]>m) m=cnt[c]; print m}' "${MAP}")
    echo "  ${SAMPLE}: max SNPs/chromosome = ${max_per_chr}"

    if [ "${max_per_chr}" -gt 50000 ]; then
        echo "  ${SAMPLE}: thinning to 50,000 SNPs/chromosome..."
        for chr in $(seq 1 ${N_CHR}); do
            n_chr=$(awk -v c="${chr}" '$1==c' "${MAP}" | wc -l)
            if [ "${n_chr}" -gt 50000 ]; then
                # thin randomly to 50,000 per chromosome
                awk -v c="${chr}" '$1==c {print $2}' "${MAP}" | \
                    shuf | head -50000 >> "${PLINK_DIR}/${SAMPLE}_extract.txt"
            else
                awk -v c="${chr}" '$1==c {print $2}' "${MAP}" >> "${PLINK_DIR}/${SAMPLE}_extract.txt"
            fi
        done
        ${PLINK2} \
            --ped "${PLINK_DIR}/${SAMPLE}.ped" \
            --map "${PLINK_DIR}/${SAMPLE}.map" \
            --chr-set ${N_CHR} \
            --extract "${PLINK_DIR}/${SAMPLE}_extract.txt" \
            --export ped \
            --out "${PLINK_DIR}/${SAMPLE}" \
            --threads 4
        rm "${PLINK_DIR}/${SAMPLE}_extract.txt"
        echo "  ${SAMPLE}: thinning done."
    fi
) &
done
wait

###############################################################################
# 4. Set up GONE run directories and INPUT_PARAMETERS_FILE
#    GONE must run from a directory containing:
#      PROGRAMMES/   (executables)
#      INPUT_PARAMETERS_FILE
#      script_GONE.sh
#      seedfile      (random seed; created fresh each run)
#      <SAMPLE>.ped
#      <SAMPLE>.map
###############################################################################

echo ""
echo "Step 4: Setting up GONE run directories..."

for SAMPLE in "${!SAMPLES[@]}"; do
    RUN_DIR="${OUTDIR}/runs/${SAMPLE}"
    mkdir -p "${RUN_DIR}"

    # Link PROGRAMMES directory (avoid copying ~50MB of executables)
    if [ ! -d "${RUN_DIR}/PROGRAMMES" ]; then
        ln -s "${GONE_TOOLS}/Linux/PROGRAMMES" "${RUN_DIR}/PROGRAMMES"
    fi
    cp "${GONE_TOOLS}/Linux/script_GONE.sh" "${RUN_DIR}/"
    chmod +x "${RUN_DIR}/script_GONE.sh"

    # Write INPUT_PARAMETERS_FILE with project-specific settings
    cat > "${RUN_DIR}/INPUT_PARAMETERS_FILE" << EOF
#INPUT_PARAMETERS_FILE
PHASE=2         ### Phase = 2 (unknown phase — unphased WGS data)
cMMb=${cMMb}    ### CentiMorgans per Megabase (avian average; Singhal 2015)
DIST=1          ### Haldane correction for recombination distances
NGEN=${GONE_NGEN}  ### Generations to look back
NBIN=${GONE_NBIN}  ### Time bins (${GONE_NGEN}/${GONE_NBIN} = $(python3 -c "print(${GONE_NGEN}//${GONE_NBIN})") generations per bin)
MAF=0.0         ### Minor allele frequency filter (0 = no filter; GONE handles internally)
ZERO=1          ### Allow SNPs with zero counts (1 = yes)
maxNCHROM=-99   ### Use all chromosomes (-99 = all)
maxNSNP=50000   ### Max SNPs per chromosome (GONE hard limit: 50,000)
hc=${GONE_hc}   ### Max recombination fraction analysed (recommended 0.05)
REPS=${GONE_REPS}   ### Bootstrap replicates (default 40)
threads=${THREADS}  ### Parallel threads
EOF

    # Copy ped/map files
    cp "${PLINK_DIR}/${SAMPLE}.ped" "${RUN_DIR}/${SAMPLE}.ped"
    cp "${PLINK_DIR}/${SAMPLE}.map" "${RUN_DIR}/${SAMPLE}.map"

    echo "  ${SAMPLE}: run directory ready → ${RUN_DIR}"
done

###############################################################################
# 5. Run GONE for each sample
#    GONE writes output to:
#      Output_Ne_<SAMPLE>    → per-generation Ne estimates
#      Output_d2_<SAMPLE>    → d² LD values
#      OUTPUT_<SAMPLE>       → full log
###############################################################################

echo ""
echo "Step 5: Running GONE for each sample..."

for SAMPLE in "${!SAMPLES[@]}"; do
(
    RUN_DIR="${OUTDIR}/runs/${SAMPLE}"
    NE_FILE="${RUN_DIR}/Output_Ne_${SAMPLE}"

    if [ -f "${NE_FILE}" ] && [ -s "${NE_FILE}" ]; then
        echo "  ${SAMPLE}: GONE output already exists — skipping"
        exit 0
    fi

    echo "  ${SAMPLE}: starting GONE..."
    cd "${RUN_DIR}"

    # Generate fresh random seed (required by GONE)
    echo "${RANDOM}" > seedfile

    bash script_GONE.sh "${SAMPLE}" > "${RUN_DIR}/gone_run.log" 2>&1
    echo "  ${SAMPLE}: GONE complete → ${NE_FILE}"
) &
done
wait   # all samples done

echo "  All GONE runs complete."

###############################################################################
# 6. Copy output files to organised results directory
###############################################################################

echo ""
echo "Step 6: Collecting GONE outputs..."

RESULTS_DIR="${OUTDIR}/results"
mkdir -p "${RESULTS_DIR}"

for SAMPLE in "${!SAMPLES[@]}"; do
    RUN_DIR="${OUTDIR}/runs/${SAMPLE}"
    for f in "Output_Ne_${SAMPLE}" "Output_d2_${SAMPLE}" "OUTPUT_${SAMPLE}" "outfileHWD"; do
        [ -f "${RUN_DIR}/${f}" ] && cp "${RUN_DIR}/${f}" "${RESULTS_DIR}/${SAMPLE}_${f##*_}" || true
    done
    # Also copy the Ne file with a .txt extension for R
    [ -f "${RESULTS_DIR}/${SAMPLE}_Ne_${SAMPLE}" ] && \
        cp "${RESULTS_DIR}/${SAMPLE}_Ne_${SAMPLE}" "${RESULTS_DIR}/${SAMPLE}_Ne.txt" 2>/dev/null || true
    [ -f "${RUN_DIR}/Output_Ne_${SAMPLE}" ] && \
        cp "${RUN_DIR}/Output_Ne_${SAMPLE}" "${RESULTS_DIR}/${SAMPLE}_Ne.txt" || true
done

echo "  Results copied to: ${RESULTS_DIR}/"

###############################################################################
# 7. Plot results with R/ggplot2
###############################################################################

echo ""
echo "Step 7: Plotting GONE Ne estimates..."

RSCRIPT_DIR="${WD}/scripts"

Rscript "${RSCRIPT_DIR}/gone_plot.R" \
    "${RESULTS_DIR}" \
    "${GENERATION_TIME}"

echo ""
echo "==================================================================="
echo "GONE analysis complete."
echo ""
echo "  PLINK input  : ${PLINK_DIR}/"
echo "  GONE runs    : ${OUTDIR}/runs/"
echo "  Ne estimates : ${RESULTS_DIR}/"
echo "  Plots        : ${OUTDIR}/plots/"
echo ""
echo "  ── Interpretation guide ────────────────────────────────────────"
echo "  GONE estimates Ne from LD decay (recent ~500 generations)."
echo "  PSMC infers Ne from coalescent intervals (>10,000 years)."
echo "  Compare both methods: agreement = stronger evidence."
echo "  With N=2 individuals, GONE CI is wide; treat with caution."
echo "  Reference: Santiago et al. 2020,"
echo "             doi:10.1093/molbev/msaa169"
echo "==================================================================="
