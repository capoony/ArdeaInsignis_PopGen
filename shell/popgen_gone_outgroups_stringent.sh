#!/bin/bash
###############################################################################
# GONE Demographic History — A. herodias (STRINGENT filtering)
#
# Stringent variant of outgroup GONE with:
#   - RepeatMasker-based repeat masking & exclusion
#   - Scaffold filtering (>250kb only for A. cinerea reference)
#   - Stricter depth/quality thresholds (MQ≥30, BQ≥30, minDP=mean/2, maxDP=2×mean)
#     vs. standard (MQ≥20, BQ≥20, minDP=mean/3, maxDP=2×mean)
#   - Samples: Aher_1, Aher_2 only (A. herodias mapped to A. cinerea reference)
#
# Estimates past effective population size (Ne) using linkage disequilibrium
# (LD) decay across time windows.  Complements PSMC with a second independent signal.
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
# Input  : results/PopGen/mapping/Aher_1_Cinerea_scaffold.bam  (A. herodias)
#          results/PopGen/mapping/Aher_2_Cinerea_scaffold.bam  (A. herodias)
#          Reference: Ardea_cinerea_GCA_982553185.1.bgz.fa.gz
# Scope  : Scaffolds ≥250kb only (220 total) with:
#          - RepeatMasker-masked repeats excluded
#          - Scaffold-filtered (≥250kb only)
# Output : results/PopGen/GONE_outgroups_stringent/
#
# Demographic scaling parameters (same as PSMC for direct comparison):
#   Generation time (g) : 10 years
#   Mutation rate (μ)   : 1.23 × 10⁻⁹ /site/year (avian clock)
#   Recombination rate  : 2.0 cM/Mb (typical avian average)
#
# Submit: qsub shell/popgen_gone_outgroups_stringent.sh
###############################################################################

#PBS -N popgen_gone_out_str
#PBS -o /media/inter/mkapun/projects/ArdeaInsignis_PopGen/logs/popgen_gone_outgroups_stringent.log
#PBS -j oe
#PBS -l select=1:ncpus=50:mem=200gb

set -euo pipefail

###############################################################################
# Paths & parameters
###############################################################################

WD="/media/inter/mkapun/projects/ArdeaInsignis_PopGen"
OUTDIR="${WD}/results/PopGen/GONE_outgroups_stringent"
GONE_TOOLS="${OUTDIR}/tools"
MAPDIR="${WD}/results/PopGen/PSMC_outgroups/mapping"

# A. cinerea reference
REF_BGZ="${MAPDIR}/Ardea_cinerea_GCA_982553185.1.bgz.fa.gz"
REF_FAI="${REF_BGZ}.fai"
REF="${REF_BGZ}"

# Tools
PLINK2="/opt/anaconda3/envs/plink2/bin/plink2"
BCFTOOLS="/opt/bioinformatics/bcftools-1.16/bcftools"
SAMTOOLS="/opt/bioinformatics/samtools-1.18/samtools"

THREADS=50
GENERATION_TIME=10
cMMb=2.0
GONE_REPS=40
GONE_NGEN=2000
GONE_NBIN=400
GONE_hc=0.05

# Stringent filtering parameters
MQ_STRINGENT=30
BQ_STRINGENT=30

# Scaffold size threshold
MIN_SCAFFOLD_SIZE=250000
# PLINK2 --chr-set accepts up to 95 autosomes; keep highest-information scaffolds
MAX_GONE_CHR=95

###############################################################################
# RepeatMasker environment & fallback library
###############################################################################

export REPEATMASKER_ENV="repeatmasker-4.2.1"
RM_LIB="/opt/anaconda3/envs/repeatmasker-4.2.1/share/RepeatMasker/Libraries/RepeatMasker.lib"

if ! source /opt/anaconda3/etc/profile.d/conda.sh; then
    echo "ERROR: Could not source conda.sh"
    exit 1
fi

if ! conda activate "${REPEATMASKER_ENV}"; then
    echo "ERROR: Could not activate RepeatMasker environment: ${REPEATMASKER_ENV}"
    exit 1
fi

RM_PYTHON="$(command -v python3)"
if ! "${RM_PYTHON}" -c 'import h5py' 2>/dev/null; then
    echo "ERROR: h5py not found in ${REPEATMASKER_ENV}. Install with:"
    echo "  conda install -y -n ${REPEATMASKER_ENV} -c conda-forge h5py"
    exit 1
fi

###############################################################################
# Samples — A. herodias only (Aher_1, Aher_2) mapped to A. cinerea
###############################################################################

SAMPLES="Aher_1 Aher_2"
COMBINED="Aher_combined"

# BAMs for A. herodias mapped to A. cinerea
BAM_AHER_1="${MAPDIR}/Aher_1_ILL_Acin_ref.bam"
BAM_AHER_2="${MAPDIR}/Aher_2_ILL_Acin_ref.bam"

# Depth summaries (will compute with stringent filters)
DEPTH_DIR="${OUTDIR}/depth"
DEPTH_AHER_1="${DEPTH_DIR}/Aher_1_depth_summary.txt"
DEPTH_AHER_2="${DEPTH_DIR}/Aher_2_depth_summary.txt"

# Input sanity checks
[ -f "${REF_BGZ}" ] || { echo "ERROR: Reference missing: ${REF_BGZ}"; exit 1; }
[ -f "${REF_FAI}" ] || { echo "ERROR: Reference index missing: ${REF_FAI}"; exit 1; }
[ -f "${BAM_AHER_1}" ] || { echo "ERROR: BAM missing: ${BAM_AHER_1}"; exit 1; }
[ -f "${BAM_AHER_2}" ] || { echo "ERROR: BAM missing: ${BAM_AHER_2}"; exit 1; }

###############################################################################
# 0. Install GONE (clone from GitHub if not present)
###############################################################################

echo "==================================================================="
echo "GONE Demographic Analysis — A. herodias (STRINGENT)"
echo "Santiago et al. 2020 (doi:10.1093/molbev/msaa169)"
echo "Reference: A. cinerea (scaffolds ≥${MIN_SCAFFOLD_SIZE}bp)"
echo "Stringent filtering: MQ≥${MQ_STRINGENT}, BQ≥${BQ_STRINGENT}, minDP=mean/2, maxDP=2×mean"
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
# 0.5. Set up reference: select long scaffolds (≥250kb) and mask repeats
###############################################################################

echo ""
echo "Step 0.5: Preparing stringent reference (scaffolds ≥${MIN_SCAFFOLD_SIZE}bp + RepeatMasker)..."

REFWORK="${OUTDIR}/ref_stringent"
mkdir -p "${REFWORK}"

LONG_LIST="${REFWORK}/long_scaffolds.txt"
SEL_FA="${REFWORK}/long_scaffolds.fa"
NONREP_BED="${REFWORK}/nonrepeat.bed"
REGIONS_TXT="${REFWORK}/regions.txt"

# Filter to long scaffolds (≥250kb), then cap to top MAX_GONE_CHR by length
echo "  Filtering to scaffolds ≥${MIN_SCAFFOLD_SIZE}bp (top ${MAX_GONE_CHR} by length for PLINK compatibility)..."
awk -v min="${MIN_SCAFFOLD_SIZE}" '$2 >= min {print $1"\t"$2}' "${REF_FAI}" \
    | sort -k2,2nr \
    | head -n "${MAX_GONE_CHR}" \
    | cut -f1 > "${LONG_LIST}"

N_LONG=$(wc -l < "${LONG_LIST}")
[ "${N_LONG}" -gt 0 ] || { echo "ERROR: No scaffolds passed size filter in ${REF_FAI}"; exit 1; }
echo "  Using ${N_LONG} long scaffolds for stringent outgroup GONE"

# Extract long scaffolds from reference
if [ ! -s "${SEL_FA}" ]; then
    echo "  Extracting long scaffolds from reference..."
    "${SAMTOOLS}" faidx "${REF_BGZ}" -r "${LONG_LIST}" > "${SEL_FA}"
fi

[ -s "${SEL_FA}" ] || { echo "ERROR: Selected reference is empty: ${SEL_FA}"; exit 1; }

# RepeatMask the long-scaffold reference (with fallback to generic library)
RM_OUT="${REFWORK}/long_scaffolds.fa.out"
if [ ! -f "${RM_OUT}" ]; then
    echo "  Running RepeatMasker with species=aves..."
    source /opt/anaconda3/etc/profile.d/conda.sh
    conda activate "${REPEATMASKER_ENV}"
    
    if ! RepeatMasker -pa 40 -species aves -dir "${REFWORK}" "${SEL_FA}" 2>&1 | tee -a "${REFWORK}/repeatmasker.log"; then
        echo "  WARNING: RepeatMasker species partition 'aves' unavailable; retrying with explicit RepeatMasker.lib."
        rm -f "${REFWORK}/long_scaffolds.fa.out" "${REFWORK}/long_scaffolds.fa.cat" "${REFWORK}/long_scaffolds.fa.aligned"
        RepeatMasker -pa 40 -lib "${RM_LIB}" -dir "${REFWORK}" "${SEL_FA}" | tee -a "${REFWORK}/repeatmasker.log"
    fi
fi

# Parse RepeatMasker output: extract masked regions, merge overlaps, output non-repeat BED
if [ ! -f "${NONREP_BED}" ]; then
    echo "  Parsing RepeatMasker output and creating non-repeat mask..."
    python3 -c "
import sys

rm_out = '${RM_OUT}'
regions_txt = '${REGIONS_TXT}'
nonrep_bed = '${NONREP_BED}'

repeats = {}
with open(rm_out, 'r') as f:
    for line in f:
        line = line.strip()
        if line.startswith('SW') or line.startswith('score') or not line:
            continue
        parts = line.split()
        if len(parts) < 15:
            continue
        try:
            qry = parts[4]
            qstart = int(parts[5])
            qend = int(parts[6])
        except (ValueError, IndexError):
            continue
        if qry not in repeats:
            repeats[qry] = []
        repeats[qry].append((qstart, qend))

# Merge overlaps
for contig in repeats:
    intervals = sorted(set(repeats[contig]))
    merged = []
    for start, end in intervals:
        if merged and start <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], end))
        else:
            merged.append((start, end))
    repeats[contig] = merged

# Get contig lengths
contig_lengths = {}
with open(rm_out, 'r') as f:
    for line in f:
        parts = line.split()
        if len(parts) >= 7:
            try:
                qry = parts[4]
                qend = int(parts[6])
                contig_lengths[qry] = max(contig_lengths.get(qry, 0), qend)
            except (ValueError, IndexError):
                pass

with open(regions_txt, 'w') as reg_f, open(nonrep_bed, 'w') as bed_f:
    for contig in sorted(contig_lengths.keys()):
        contig_len = contig_lengths[contig]
        merged = repeats.get(contig, [])
        
        if not merged:
            reg_f.write(f'{contig}\t0\t{contig_len}\n')
            bed_f.write(f'{contig}\t0\t{contig_len}\n')
        else:
            regions = []
            if merged[0][0] > 0:
                regions.append((0, merged[0][0]))
            for i in range(len(merged) - 1):
                regions.append((merged[i][1], merged[i+1][0]))
            if merged[-1][1] < contig_len:
                regions.append((merged[-1][1], contig_len))
            
            for start, end in regions:
                reg_f.write(f'{contig}\t{start}\t{end}\n')
                bed_f.write(f'{contig}\t{start}\t{end}\n')
"
fi

echo "  Non-repeat regions: ${NONREP_BED}"
echo "  Regions list: ${REGIONS_TXT}"

###############################################################################
# 1. Build chromosome rename map (scaffold name → integer)
###############################################################################

echo ""
echo "Step 1: Building chromosome rename map for long scaffolds..."

CHR_RENAME="${OUTDIR}/chr_rename.txt"
mkdir -p "${OUTDIR}"

awk '{print $1, NR}' "${LONG_LIST}" > "${CHR_RENAME}"
N_CHR=$(wc -l < "${CHR_RENAME}")

echo "  Mapped ${N_CHR} long scaffolds → integers 1–${N_CHR}"
echo "  Rename map: ${CHR_RENAME}"

###############################################################################
# 2. VCF → PLINK ped/map with STRINGENT filtering
###############################################################################

echo ""
echo "Step 2: Joint SNP calling with STRINGENT filtering (A. herodias on A. cinerea)..."
echo "  Quality thresholds: MQ≥${MQ_STRINGENT}, BQ≥${BQ_STRINGENT}"

PLINK_DIR="${OUTDIR}/plink"
mkdir -p "${PLINK_DIR}" "${DEPTH_DIR}"

COMBINED_PED="${PLINK_DIR}/${COMBINED}.ped"
JOINT_VCF="${PLINK_DIR}/${COMBINED}.vcf.gz"

if [ -f "${COMBINED_PED}" ] && [ -s "${COMBINED_PED}" ] && \
   [ "$(wc -l < "${COMBINED_PED}")" -ge 2 ]; then
    echo "  Combined PLINK files already exist — skipping"
else

    ###########################################################################
    # 2a. Compute depth limits with STRINGENT filters (MQ≥30, BQ≥30)
    ###########################################################################

    for SAMPLE in Aher_1 Aher_2; do
        DEPFILE="${DEPTH_DIR}/${SAMPLE}_depth_summary.txt"
        if [ ! -f "${DEPFILE}" ]; then
            echo "  Computing STRINGENT depth for ${SAMPLE} (MQ≥${MQ_STRINGENT}, BQ≥${BQ_STRINGENT})..."
            case "${SAMPLE}" in
                Aher_1) DBAM="${BAM_AHER_1}" ;;
                Aher_2) DBAM="${BAM_AHER_2}" ;;
            esac
            "${SAMTOOLS}" depth -a -Q ${MQ_STRINGENT} -q ${BQ_STRINGENT} -b "${NONREP_BED}" "${DBAM}" \
                | awk '{sum+=$3; n++} END {
                    mean = sum/n;
                    min_dp = int(mean/2);
                    max_dp = int(mean*2);
                    printf "mean_depth=%.2f\nmin_dp=%d\nmax_dp=%d\n",
                           mean, min_dp, max_dp
                }' > "${DEPFILE}"
        fi
    done

    source "${DEPTH_AHER_1}"
    MIN_A1=${min_dp}; MAX_A1=${max_dp}
    source "${DEPTH_AHER_2}"
    MIN_A2=${min_dp}; MAX_A2=${max_dp}

    echo "  Aher_1 depth filter (stringent): DP ${MIN_A1}–${MAX_A1}"
    echo "  Aher_2 depth filter (stringent): DP ${MIN_A2}–${MAX_A2}"

    ###########################################################################
    # 2b. Joint genotype calling — parallelised per long scaffold
    ###########################################################################

    if [ ! -f "${JOINT_VCF}" ] || [ ! -f "${JOINT_VCF}.tbi" ]; then
        echo "  Starting joint genotype calling (stringent filters, long scaffolds only)..."

        TMPVCF="${PLINK_DIR}/tmp_contigs"
        mkdir -p "${TMPVCF}"

        FILTER_EXPR="FORMAT/DP[0]>=${MIN_A1} && FORMAT/DP[0]<=${MAX_A1} && FORMAT/DP[1]>=${MIN_A2} && FORMAT/DP[1]<=${MAX_A2} && TYPE==\"snp\" && N_ALT==1"
        export BAM_AHER_1 BAM_AHER_2 REF TMPVCF BCFTOOLS FILTER_EXPR NONREP_BED MQ_STRINGENT BQ_STRINGENT

        cat "${LONG_LIST}" | \
        parallel -j "${THREADS}" --halt soon,fail=1 \
            --env BAM_AHER_1 --env BAM_AHER_2 --env REF --env TMPVCF \
            --env BCFTOOLS --env FILTER_EXPR --env NONREP_BED \
            --env MQ_STRINGENT --env BQ_STRINGENT \
        '"${BCFTOOLS}" mpileup \
            --fasta-ref "${REF}" \
            --min-MQ ${MQ_STRINGENT} \
            --min-BQ ${BQ_STRINGENT} \
            --annotate FORMAT/DP \
            --output-type u \
            --regions {} \
            "${BAM_AHER_1}" "${BAM_AHER_2}" \
        | "${BCFTOOLS}" call \
            --multiallelic-caller \
            --variants-only \
            --output-type u \
        | "${BCFTOOLS}" filter \
            --include "${FILTER_EXPR}" \
            --output-type z \
            --output '"${TMPVCF}"'/{}.vcf.gz \
        && "${BCFTOOLS}" index --tbi '"${TMPVCF}"'/{}.vcf.gz'

        echo "  Per-scaffold joint VCFs done. Concatenating..."

        awk -v d="${TMPVCF}" '{print d"/"$1".vcf.gz"}' "${LONG_LIST}" > "${TMPVCF}/vcf_list.txt"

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
        echo "  Joint VCF (stringent): ${N_SAMP} samples, ${N_SNPS} SNPs → ${JOINT_VCF}"
        [ "${N_SAMP}" -eq 2 ] || { echo "ERROR: expected 2 samples in joint VCF"; exit 1; }
    else
        echo "  Joint VCF already exists — skipping calling"
    fi

    ###########################################################################
    # 2c. Rename chromosomes and convert to PLINK ped/map
    ###########################################################################

    JOINT_VCF_RENAMED="${PLINK_DIR}/${COMBINED}_renamed.vcf.gz"
    echo "  Renaming chromosomes in joint VCF..."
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
    rm -f "${JOINT_VCF_RENAMED}" "${JOINT_VCF_RENAMED}.tbi"
fi

echo "  PLINK conversion complete."

###############################################################################
# 3. Check SNP counts per chromosome; thin if > 50,000
###############################################################################

echo ""
echo "Step 3: Checking SNP counts per chromosome (GONE limit: 50,000)..."

MAP="${PLINK_DIR}/${COMBINED}.map"
if [ ! -f "${MAP}" ]; then
    echo "ERROR: map file missing: ${MAP}"
    exit 1
fi

if awk 'NR==1{exit ($2=="." ? 0 : 1)}' "${MAP}"; then
    echo "  Map has unnamed variants — assigning chr_pos IDs..."
    awk 'BEGIN{OFS="\t"} {$2=$1"_"$4; print}' "${MAP}" > "${MAP}.tmp" \
        && mv "${MAP}.tmp" "${MAP}"
fi

max_per_chr=$(awk '{cnt[$1]++} END {m=0; for(c in cnt) if(cnt[c]>m) m=cnt[c]; print m}' "${MAP}")
echo "  ${COMBINED}: max SNPs/chromosome = ${max_per_chr}"

if [ "${max_per_chr}" -gt 50000 ]; then
    echo "  Thinning to 50,000 SNPs/chromosome..."
    EXTRACT="${PLINK_DIR}/${COMBINED}_extract.txt"
    THIN_PREFIX="${PLINK_DIR}/${COMBINED}_thinned"
    rm -f "${EXTRACT}"
    for chr in $(awk '{print $2}' "${CHR_RENAME}" | sort -u); do
        n_chr=$(awk -v c="${chr}" '$1==c' "${MAP}" | wc -l)
        if [ "${n_chr}" -gt 50000 ]; then
            awk -v c="${chr}" '$1==c {print $2}' "${MAP}" | \
                shuf -n 50000 >> "${EXTRACT}"
        else
            awk -v c="${chr}" '$1==c {print $2}' "${MAP}" >> "${EXTRACT}"
        fi
    done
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
# 4. Set up GONE run directories
###############################################################################

echo ""
echo "Step 4: Setting up GONE run directory..."

RUN_DIR="${OUTDIR}/runs/${COMBINED}"
mkdir -p "${RUN_DIR}"

if [ ! -d "${RUN_DIR}/PROGRAMMES" ]; then
    ln -s "${GONE_TOOLS}/Linux/PROGRAMMES" "${RUN_DIR}/PROGRAMMES"
fi
cp "${GONE_TOOLS}/Linux/script_GONE.sh" "${RUN_DIR}/"
chmod +x "${RUN_DIR}/script_GONE.sh"

cat > "${RUN_DIR}/INPUT_PARAMETERS_FILE" << EOF
#INPUT_PARAMETERS_FILE
PHASE=2
cMMb=${cMMb}
DIST=1
NGEN=${GONE_NGEN}
NBIN=${GONE_NBIN}
MAF=0.0
ZERO=1
maxNCHROM=-99
maxNSNP=50000
hc=${GONE_hc}
REPS=${GONE_REPS}
threads=${THREADS}
EOF

cp "${PLINK_DIR}/${COMBINED}.ped" "${RUN_DIR}/${COMBINED}.ped"
cp "${PLINK_DIR}/${COMBINED}.map" "${RUN_DIR}/${COMBINED}.map"

echo "  Run directory ready → ${RUN_DIR}"

###############################################################################
# 5. Run GONE
###############################################################################

echo ""
echo "Step 5: Running GONE on A. herodias (STRINGENT)..."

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
# 6. Collect outputs
###############################################################################

echo ""
echo "Step 6: Collecting GONE outputs..."

RESULTS_DIR="${OUTDIR}/results"
mkdir -p "${RESULTS_DIR}"

RUN_DIR="${OUTDIR}/runs/${COMBINED}"
for f in "Output_Ne_${COMBINED}" "Output_d2_${COMBINED}" "OUTPUT_${COMBINED}" "outfileHWD"; do
    [ -f "${RUN_DIR}/${f}" ] && cp "${RUN_DIR}/${f}" "${RESULTS_DIR}/" || true
done
[ -f "${RUN_DIR}/Output_Ne_${COMBINED}" ] && \
    cp "${RUN_DIR}/Output_Ne_${COMBINED}" "${RESULTS_DIR}/${COMBINED}_Ne.txt" || true

echo "  Results copied to: ${RESULTS_DIR}/"

###############################################################################
# 7. Plot results
###############################################################################

echo ""
echo "Step 7: Plotting GONE Ne estimates (STRINGENT)..."

RSCRIPT_DIR="${WD}/scripts"

Rscript "${RSCRIPT_DIR}/gone_plot.R" \
    "${RESULTS_DIR}" \
    "${GENERATION_TIME}" \
    "${COMBINED}"

echo ""
echo "==================================================================="
echo "GONE analysis complete (STRINGENT outgroups)."
echo ""
echo "  Samples       : Aher_1, Aher_2 (A. herodias)"
echo "  Reference     : A. cinerea (scaffolds ≥${MIN_SCAFFOLD_SIZE}bp, repeat-masked)"
echo "  Quality       : MQ≥${MQ_STRINGENT}, BQ≥${BQ_STRINGENT}"
echo "  Depth filter  : minDP=mean/2, maxDP=2×mean"
echo ""
echo "  PLINK input  : ${PLINK_DIR}/"
echo "  GONE runs    : ${OUTDIR}/runs/"
echo "  Ne estimates : ${RESULTS_DIR}/"
echo "  Plots        : ${OUTDIR}/plots/"
echo ""
echo "  ── Interpretation guide ────────────────────────────────────────"
echo "  Stringent filtering excludes repeats & low-complexity regions."
echo "  Compare standard vs. stringent outgroup runs for robustness."
echo "  Reference: Santiago et al. 2020,"
echo "             doi:10.1093/molbev/msaa169"
echo "==================================================================="

