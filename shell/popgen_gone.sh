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
#PBS -l select=1:ncpus=50:mem=200gb

set -euo pipefail

###############################################################################
# Paths & parameters
###############################################################################

WD="/media/inter/mkapun/projects/ArdeaInsignis_PopGen"
VCF_DIR="${WD}/results/PopGen/ROH/vcf"
OUTDIR="${WD}/results/PopGen/GONE"
GONE_TOOLS="${OUTDIR}/tools"              # GONE repo clone lives here
REF_FAI="${WD}/results/PopGen/mapping/ragtag.scaffold.bgz.fa.gz.fai"
REF="${WD}/results/PopGen/mapping/ragtag.scaffold.bgz.fa.gz"

PLINK2="/opt/anaconda3/envs/plink2/bin/plink2"
BCFTOOLS="/opt/bioinformatics/bcftools-1.16/bcftools"
SAMTOOLS="/opt/bioinformatics/samtools-1.18/samtools"

THREADS=50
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
# Samples — GONE requires >= 2 diploid individuals.
# Both Ains_04 and Ains_1_2 are merged into a single 2-individual ped/map
# ("Ains_combined") before running GONE.  Individual ped files are produced
# as intermediates but GONE is run ONLY on the combined file.
###############################################################################

VCF_04="${VCF_DIR}/Ains_04.vcf.gz"
VCF_1_2="${VCF_DIR}/Ains_1_2.vcf.gz"
COMBINED="Ains_combined"

# BAMs used for joint genotype calling (same as ROH / PSMC pipelines)
BAM_04="${WD}/results/PopGen/mapping/Ains_04_ILL_scaffold.bam"
BAM_1_2="${WD}/results/PopGen/mapping/Ains_1_2_ILL_scaffold.bam"

# Per-sample depth summaries produced by popgen_roh.sh (reuse to avoid recomputing)
DEPTH_04="${WD}/results/PopGen/ROH/depth/Ains_04_depth_summary.txt"
DEPTH_1_2="${WD}/results/PopGen/ROH/depth/Ains_1_2_depth_summary.txt"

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
echo "Step 2: Joint SNP calling of both samples → combined 2-individual PLINK ped/map..."
echo "  (per-sample ROH VCFs in ${VCF_DIR}/ are left untouched)"

PLINK_DIR="${OUTDIR}/plink"
mkdir -p "${PLINK_DIR}"

COMBINED_PED="${PLINK_DIR}/${COMBINED}.ped"
JOINT_VCF="${PLINK_DIR}/${COMBINED}.vcf.gz"

if [ -f "${COMBINED_PED}" ] && [ -s "${COMBINED_PED}" ] && \
   [ "$(wc -l < "${COMBINED_PED}")" -ge 2 ]; then
    echo "  Combined PLINK files already exist — skipping"
else

    ###########################################################################
    # 2a. Load per-sample depth limits from ROH pipeline (or compute fresh)
    ###########################################################################

    for DEPF in "${DEPTH_04}" "${DEPTH_1_2}"; do
        SNAME=$(basename "${DEPF}" _depth_summary.txt)
        if [ ! -f "${DEPF}" ]; then
            echo "  Computing depth for ${SNAME} (ROH depth file absent)..."
            case "${SNAME}" in
                Ains_04)  DBAM="${BAM_04}"  ;;
                Ains_1_2) DBAM="${BAM_1_2}" ;;
            esac
            mkdir -p "$(dirname "${DEPF}")"
            "${SAMTOOLS}" depth -a -Q 20 -q 20 "${DBAM}" \
                | awk '{sum+=$3; n++} END {
                    mean = sum/n;
                    printf "mean_depth=%.2f\nmin_dp=%d\nmax_dp=%d\n",
                           mean, int(mean/3), int(mean*2)
                }' > "${DEPF}"
        fi
    done

    # Use the lower of the two min_dp values (more conservative; avoids
    # discarding sites where one sample has slightly lower coverage).
    source "${DEPTH_04}"
    MIN_04=${min_dp}; MAX_04=${max_dp}
    source "${DEPTH_1_2}"
    MIN_12=${min_dp}; MAX_12=${max_dp}

    echo "  Ains_04  depth filter: DP ${MIN_04}–${MAX_04}"
    echo "  Ains_1_2 depth filter: DP ${MIN_12}–${MAX_12}"

    ###########################################################################
    # 2b. Joint genotype calling — both BAMs together, parallelised per contig
    #     bcftools mpileup accepts multiple BAMs → produces a multi-sample VCF.
    #     We restrict to the 31 CM-scaffold chromosomes and call SNPs only.
    ###########################################################################

    if [ ! -f "${JOINT_VCF}" ] || [ ! -f "${JOINT_VCF}.tbi" ]; then
        echo "  Starting joint genotype calling (parallelised per contig)..."

        TMPVCF="${PLINK_DIR}/tmp_contigs"
        mkdir -p "${TMPVCF}"

        # Pre-expand depth limits into the filter string so that parallel
        # sub-shells see literal numbers, not unexpanded variable names.
        FILTER_EXPR="FORMAT/DP[0]>=${MIN_04} && FORMAT/DP[0]<=${MAX_04} && FORMAT/DP[1]>=${MIN_12} && FORMAT/DP[1]<=${MAX_12} && TYPE==\"snp\" && N_ALT==1"
        export BAM_04 BAM_1_2 REF TMPVCF BCFTOOLS FILTER_EXPR

        grep "^CM" "${REF_FAI}" | cut -f1 | \
        parallel -j "${THREADS}" --halt soon,fail=1 \
            --env BAM_04 --env BAM_1_2 --env REF --env TMPVCF \
            --env BCFTOOLS --env FILTER_EXPR \
        '"${BCFTOOLS}" mpileup \
            --fasta-ref "${REF}" \
            --min-MQ 20 \
            --min-BQ 20 \
            --annotate FORMAT/DP \
            --output-type u \
            --regions {} \
            "${BAM_04}" "${BAM_1_2}" \
        | "${BCFTOOLS}" call \
            --multiallelic-caller \
            --variants-only \
            --output-type u \
        | "${BCFTOOLS}" filter \
            --include "${FILTER_EXPR}" \
            --output-type z \
            --output '"${TMPVCF}"'/{}.vcf.gz \
        && "${BCFTOOLS}" index --tbi '"${TMPVCF}"'/{}.vcf.gz'

        echo "  Per-contig joint VCFs done. Concatenating..."

        grep "^CM" "${REF_FAI}" | cut -f1 | \
            awk -v d="${TMPVCF}" '{print d"/"$1".vcf.gz"}' > "${TMPVCF}/vcf_list.txt"

        ${BCFTOOLS} concat \
            --file-list "${TMPVCF}/vcf_list.txt" \
            --allow-overlaps \
            --output-type z \
            --threads "${THREADS}" \
            --output "${JOINT_VCF}"

        ${BCFTOOLS} index -t "${JOINT_VCF}"
        rm -rf "${TMPVCF}"

        N_SNPS=$(${BCFTOOLS} stats "${JOINT_VCF}" | awk '/^SN.*number of SNPs/{print $6}')
        N_SAMP=$(${BCFTOOLS} query -l "${JOINT_VCF}" | wc -l)
        echo "  Joint VCF: ${N_SAMP} samples, ${N_SNPS} SNPs → ${JOINT_VCF}"
        [ "${N_SAMP}" -eq 2 ] || { echo "ERROR: expected 2 samples in joint VCF"; exit 1; }
    else
        echo "  Joint VCF already exists — skipping calling"
    fi

    ###########################################################################
    # 2c. Rename chromosomes in joint VCF (scaffold names → integers 1–31)
    #     then convert to PLINK ped/map.
    #     --set-missing-var-ids @:# gives every SNP a unique chr_pos ID,
    #     which is required for --extract-based thinning in Step 3.
    ###########################################################################

    JOINT_VCF_RENAMED="${PLINK_DIR}/${COMBINED}_renamed.vcf.gz"
    echo "  Renaming chromosomes in joint VCF (scaffold → integer)..."
    ${BCFTOOLS} annotate \
        --rename-chrs "${CHR_RENAME}" \
        -O z -o "${JOINT_VCF_RENAMED}" \
        "${JOINT_VCF}"
    ${BCFTOOLS} index -t "${JOINT_VCF_RENAMED}"

    echo "  Converting joint VCF → PLINK ped/map..."
    ${PLINK2} \
        --vcf "${JOINT_VCF_RENAMED}" \
        --chr-set ${N_CHR} \
        --snps-only \
        --max-alleles 2 \
        --min-alleles 2 \
        --geno 0 \
        --set-missing-var-ids @:# \
        --export ped \
        --out "${PLINK_DIR}/${COMBINED}" \
        --threads "${THREADS}" \
        --no-psam-pheno

    NLINES=$(wc -l < "${COMBINED_PED}")
    echo "  Combined ped has ${NLINES} individuals (expected 2)"
    [ "${NLINES}" -ge 2 ] || { echo "ERROR: combined ped has < 2 rows"; exit 1; }
    echo "  ped/map written to ${PLINK_DIR}/${COMBINED}.{ped,map}"
    rm -f "${JOINT_VCF_RENAMED}" "${JOINT_VCF_RENAMED}.tbi"
fi

echo "  PLINK conversion complete."

###############################################################################
# 3. Check SNP counts per chromosome; thin if > 50,000 (GONE hard limit)
#    plink2 thin-count is run per chromosome if needed.
###############################################################################

echo ""
echo "Step 3: Checking SNP counts per chromosome (GONE limit: 50,000)..."

MAP="${PLINK_DIR}/${COMBINED}.map"
if [ ! -f "${MAP}" ]; then
    echo "ERROR: map file missing: ${MAP}"
    exit 1
fi

# Ensure all variants have unique chr_pos IDs (plink2 may have written '.' for
# unnamed VCF variants; --extract is ID-based so '.' defeats thinning).
if awk 'NR==1{exit ($2=="." ? 0 : 1)}' "${MAP}"; then
    echo "  Map has unnamed variants — assigning chr_pos IDs..."
    awk 'BEGIN{OFS="\t"} {$2=$1"_"$4; print}' "${MAP}" > "${MAP}.tmp" \
        && mv "${MAP}.tmp" "${MAP}"
    echo "  IDs assigned."
fi

max_per_chr=$(awk '{cnt[$1]++} END {m=0; for(c in cnt) if(cnt[c]>m) m=cnt[c]; print m}' "${MAP}")
echo "  ${COMBINED}: max SNPs/chromosome = ${max_per_chr}"

if [ "${max_per_chr}" -gt 50000 ]; then
    echo "  Thinning to 50,000 SNPs/chromosome..."
    EXTRACT="${PLINK_DIR}/${COMBINED}_extract.txt"
    THIN_PREFIX="${PLINK_DIR}/${COMBINED}_thinned"
    rm -f "${EXTRACT}"
    for chr in $(seq 1 ${N_CHR}); do
        n_chr=$(awk -v c="${chr}" '$1==c' "${MAP}" | wc -l)
        if [ "${n_chr}" -gt 50000 ]; then
            awk -v c="${chr}" '$1==c {print $2}' "${MAP}" | \
                shuf -n 50000 >> "${EXTRACT}"
        else
            awk -v c="${chr}" '$1==c {print $2}' "${MAP}" >> "${EXTRACT}"
        fi
    done
    # Write to a temp prefix to avoid reading and writing the same file
    ${PLINK2} \
        --ped "${PLINK_DIR}/${COMBINED}.ped" \
        --map "${MAP}" \
        --chr-set ${N_CHR} \
        --extract "${EXTRACT}" \
        --export ped \
        --out "${THIN_PREFIX}" \
        --threads "${THREADS}"
    mv "${THIN_PREFIX}.ped" "${PLINK_DIR}/${COMBINED}.ped"
    mv "${THIN_PREFIX}.map" "${PLINK_DIR}/${COMBINED}.map"
    rm -f "${EXTRACT}" "${THIN_PREFIX}.log"
    echo "  Thinning done."
else
    echo "  No thinning needed."
fi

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
echo "Step 4: Setting up GONE run directory for ${COMBINED}..."

RUN_DIR="${OUTDIR}/runs/${COMBINED}"
mkdir -p "${RUN_DIR}"

# Link PROGRAMMES directory (avoid copying ~50MB of executables)
if [ ! -d "${RUN_DIR}/PROGRAMMES" ]; then
    ln -s "${GONE_TOOLS}/Linux/PROGRAMMES" "${RUN_DIR}/PROGRAMMES"
fi
cp "${GONE_TOOLS}/Linux/script_GONE.sh" "${RUN_DIR}/"
chmod +x "${RUN_DIR}/script_GONE.sh"

# Write INPUT_PARAMETERS_FILE
cat > "${RUN_DIR}/INPUT_PARAMETERS_FILE" << EOF
#INPUT_PARAMETERS_FILE
PHASE=2         ### Phase = 2 (unknown phase — unphased WGS data)
cMMb=${cMMb}    ### CentiMorgans per Megabase (avian average; Singhal 2015)
DIST=1          ### Haldane correction for recombination distances
NGEN=${GONE_NGEN}  ### Generations to look back
NBIN=${GONE_NBIN}  ### Time bins
MAF=0.0         ### Minor allele frequency filter (0 = no filter)
ZERO=1          ### Allow SNPs with zero counts
maxNCHROM=-99   ### Use all chromosomes
maxNSNP=50000   ### Max SNPs per chromosome (GONE hard limit)
hc=${GONE_hc}   ### Max recombination fraction analysed
REPS=${GONE_REPS}   ### Bootstrap replicates
threads=${THREADS}  ### Parallel threads
EOF

# Copy combined ped/map
cp "${PLINK_DIR}/${COMBINED}.ped" "${RUN_DIR}/${COMBINED}.ped"
cp "${PLINK_DIR}/${COMBINED}.map" "${RUN_DIR}/${COMBINED}.map"

echo "  Run directory ready → ${RUN_DIR}"
echo "  Individuals in ped : $(wc -l < "${RUN_DIR}/${COMBINED}.ped")"

###############################################################################
# 5. Run GONE for each sample
#    GONE writes output to:
#      Output_Ne_<SAMPLE>    → per-generation Ne estimates
#      Output_d2_<SAMPLE>    → d² LD values
#      OUTPUT_<SAMPLE>       → full log
###############################################################################

echo ""
echo "Step 5: Running GONE on combined 2-individual dataset..."

RUN_DIR="${OUTDIR}/runs/${COMBINED}"
NE_FILE="${RUN_DIR}/Output_Ne_${COMBINED}"

if [ -f "${NE_FILE}" ] && [ -s "${NE_FILE}" ]; then
    echo "  GONE output already exists — skipping"
else
    echo "  Starting GONE (${COMBINED})..."
    cd "${RUN_DIR}"
    echo "${RANDOM}" > seedfile
    bash script_GONE.sh "${COMBINED}" > "${RUN_DIR}/gone_run.log" 2>&1
    echo "  GONE complete → ${NE_FILE}"
fi

echo "  GONE run complete."

###############################################################################
# 6. Copy output files to organised results directory
###############################################################################

echo ""
echo "Step 6: Collecting GONE outputs..."

RESULTS_DIR="${OUTDIR}/results"
mkdir -p "${RESULTS_DIR}"

RUN_DIR="${OUTDIR}/runs/${COMBINED}"
for f in "Output_Ne_${COMBINED}" "Output_d2_${COMBINED}" "OUTPUT_${COMBINED}" "outfileHWD"; do
    [ -f "${RUN_DIR}/${f}" ] && cp "${RUN_DIR}/${f}" "${RESULTS_DIR}/" || true
done
# Symlink with .txt suffix for R compatibility
[ -f "${RUN_DIR}/Output_Ne_${COMBINED}" ] && \
    cp "${RUN_DIR}/Output_Ne_${COMBINED}" "${RESULTS_DIR}/${COMBINED}_Ne.txt" || true

echo "  Results copied to: ${RESULTS_DIR}/"

###############################################################################
# 7. Plot results with R/ggplot2
###############################################################################

echo ""
echo "Step 7: Plotting GONE Ne estimates..."

RSCRIPT_DIR="${WD}/scripts"

Rscript "${RSCRIPT_DIR}/gone_plot.R" \
    "${RESULTS_DIR}" \
    "${GENERATION_TIME}" \
    "${COMBINED}"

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
echo "  With N=2 individuals (4 haplotypes), GONE CI is very wide;"
echo "  treat results as indicative only — do not over-interpret."
echo "  Reference: Santiago et al. 2020,"
echo "             doi:10.1093/molbev/msaa169"
echo "==================================================================="
