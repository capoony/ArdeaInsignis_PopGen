#!/bin/bash
###############################################################################
# PSMC Demographic History — Outgroups (STRINGENT) with A. insignis Reference
#
# Stringent variant with:
#   1) RepeatMasker-based repeat masking and exclusion from consensus calling
#   2) Scaffold filter: A. insignis ragtag scaffolds > 250 kb only
#   3) Stricter filters: MQ >= 30, BQ >= 30, minDP = mean/2, maxDP = 2*mean
#   4) Reference genome: A. insignis ragtag-scaffolded assembly (instead of A. cinerea)
#
# Input : results/PopGen/PSMC_outgroups/mapping/<SAMPLE>_ILL_Ains_ref.bam
# Ref   : results/denovo/results/scaffolding/ragtag/ragtag.scaffold.fasta
# Output: results/PopGen/PSMC_outgroups_stringent_ains_ref/
# Samples (current run set): Aher_1, Aher_2
#
# Submit: qsub shell/popgen_psmc_outgroups_stringent_ains_ref.sh
###############################################################################

#PBS -N popgen_psmc_outgroups_str_ains
#PBS -o /media/inter/mkapun/projects/ArdeaInsignis_PopGen/logs/popgen_psmc_outgroups_stringent_ains_ref.log
#PBS -j oe
#PBS -l select=1:ncpus=100:mem=400gb

set -euo pipefail

WD="/media/inter/mkapun/projects/ArdeaInsignis_PopGen"
MAPDIR="${WD}/results/PopGen/PSMC_outgroups/mapping"
REF_FA="${WD}/results/denovo/results/scaffolding/ragtag/ragtag.scaffold.fasta"
OUTDIR="${WD}/results/PopGen/PSMC_outgroups_stringent_ains_ref"
REFWORK="${OUTDIR}/ref_stringent"
RM_LIB="/opt/anaconda3/envs/repeatmasker-4.2.1/share/RepeatMasker/Libraries/RepeatMasker.lib"
THREADS=100
SAMPLE_THREADS=25
BOOTSTRAP=100
BOOTSTRAP_THREADS=25

GENERATION_TIME=10
MU_PER_GEN="1.23e-8"
THETA=5
RHO=5

export PATH="/opt/anaconda3/envs/psmc-0.6.5/bin:/opt/anaconda3/envs/busco_6.0.0/bin:/opt/bioinformatics/bcftools-1.16:/opt/bioinformatics/bcftools-1.16/misc:${PATH}"
SAMTOOLS=/opt/bioinformatics/samtools-1.18/samtools

mkdir -p "${OUTDIR}"/{depth,consensus,psmcfa,psmc,bootstrap,plots,regions} "${REFWORK}"

###############################################################################
# Preflight: require Aher BAMs mapped to A. insignis reference
###############################################################################

for SAMPLE in Aher_1 Aher_2; do
    BAM_REQ="${MAPDIR}/${SAMPLE}_ILL_Ains_ref.bam"
    if [ ! -f "${BAM_REQ}" ]; then
        echo "ERROR: Required BAM missing: ${BAM_REQ}"
        echo "Run mapping first with shell/popgen_map_outgroups_ains_ref.sh"
        exit 1
    fi
done

###############################################################################
# 0) Build stringent reference regions: scaffolds >= 250 kb + RepeatMasker
###############################################################################

LONG_LIST="${REFWORK}/Ains_scaffolds_ge250kb.txt"
SEL_FA="${REFWORK}/ArdeaInsignis.scaf_ge250kb.fa"
RM_OUT="${REFWORK}/ArdeaInsignis.scaf_ge250kb.fa.out"
NONREP_REGIONS="${REFWORK}/ArdeaInsignis.scaf_ge250kb.nonrepeat.regions.txt"
NONREP_BED="${REFWORK}/ArdeaInsignis.scaf_ge250kb.nonrepeat.bed"

# Ensure reference has .fai index
if [ ! -f "${REF_FA}.fai" ]; then
    "${SAMTOOLS}" faidx "${REF_FA}"
fi

if [ ! -s "${LONG_LIST}" ]; then
    awk '$2 >= 250000 {print $1}' "${REF_FA}.fai" > "${LONG_LIST}"
fi

if [ ! -s "${SEL_FA}" ]; then
    "${SAMTOOLS}" faidx "${REF_FA}" -r "${LONG_LIST}" > "${SEL_FA}"
    "${SAMTOOLS}" faidx "${SEL_FA}"
fi

if [ ! -s "${RM_OUT}" ]; then
    source /opt/anaconda3/etc/profile.d/conda.sh
    conda activate repeatmasker-4.2.1
    python3 - <<'PY'
import importlib.util
import subprocess
import sys

if importlib.util.find_spec("h5py") is None:
    subprocess.check_call([sys.executable, "-m", "pip", "install", "--quiet", "h5py"])
PY
    echo "Running RepeatMasker with species=aves ..."
    if ! RepeatMasker -pa 40 -species aves -dir "${REFWORK}" "${SEL_FA}"; then
        echo "WARNING: RepeatMasker species partition 'aves' unavailable; retrying with explicit RepeatMasker.lib."
        rm -f "${REFWORK}/$(basename "${SEL_FA}").out" \
              "${REFWORK}/$(basename "${SEL_FA}").tbl" \
              "${REFWORK}/$(basename "${SEL_FA}").cat.gz" \
              "${REFWORK}/$(basename "${SEL_FA}").masked"
        RepeatMasker -pa 40 -lib "${RM_LIB}" -dir "${REFWORK}" "${SEL_FA}"
    fi
    conda deactivate
fi

if [ ! -s "${NONREP_REGIONS}" ] || [ ! -s "${NONREP_BED}" ]; then
    python3 - <<'PY'
import re
from pathlib import Path

fai = Path("/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/PopGen/PSMC_outgroups_stringent_ains_ref/ref_stringent/ArdeaInsignis.scaf_ge250kb.fa.fai")
rm_out = Path("/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/PopGen/PSMC_outgroups_stringent_ains_ref/ref_stringent/ArdeaInsignis.scaf_ge250kb.fa.out")
out_regions = Path("/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/PopGen/PSMC_outgroups_stringent_ains_ref/ref_stringent/ArdeaInsignis.scaf_ge250kb.nonrepeat.regions.txt")
out_bed = Path("/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/PopGen/PSMC_outgroups_stringent_ains_ref/ref_stringent/ArdeaInsignis.scaf_ge250kb.nonrepeat.bed")

lengths = {}
for line in fai.read_text().splitlines():
    if not line.strip():
        continue
    c, l, *_ = line.split("\t")
    lengths[c] = int(l)

repeats = {c: [] for c in lengths}
for line in rm_out.read_text(errors="ignore").splitlines():
    s = line.strip()
    if not s or s.startswith("SW") or s.startswith("score"):
        continue
    parts = re.split(r"\s+", s)
    if len(parts) < 7:
        continue
    contig = parts[4]
    if contig not in lengths:
        continue
    try:
        b = int(parts[5])
        e = int(parts[6])
    except ValueError:
        continue
    if b > e:
        b, e = e, b
    b = max(1, b)
    e = min(lengths[contig], e)
    if b <= e:
        repeats[contig].append((b, e))

with out_regions.open("w") as fr, out_bed.open("w") as fb:
    for c in sorted(lengths):
        L = lengths[c]
        ints = sorted(repeats[c])
        merged = []
        for b, e in ints:
            if not merged or b > merged[-1][1] + 1:
                merged.append([b, e])
            else:
                merged[-1][1] = max(merged[-1][1], e)

        cur = 1
        for b, e in merged:
            if cur < b:
                fr.write(f"{c}:{cur}-{b-1}\n")
                fb.write(f"{c}\t{cur-1}\t{b-1}\n")
            cur = e + 1
        if cur <= L:
            fr.write(f"{c}:{cur}-{L}\n")
            fb.write(f"{c}\t{cur-1}\t{L}\n")
PY
fi

###############################################################################
# Per-sample PSMC
###############################################################################

for SAMPLE in Aher_1 Aher_2; do
(
    BAM="${MAPDIR}/${SAMPLE}_ILL_Ains_ref.bam"

    echo "==================================================================="
    echo "PSMC OUTGROUP STRINGENT (A. insignis ref) — ${SAMPLE}"
    echo "==================================================================="

    if [ ! -f "${BAM}" ]; then
        echo "ERROR: BAM missing: ${BAM}"
        exit 1
    fi
    if [ ! -f "${BAM}.bai" ]; then
        "${SAMTOOLS}" index -@ "${SAMPLE_THREADS}" "${BAM}"
    fi

    DEPTH_FILE="${OUTDIR}/depth/${SAMPLE}_depth.txt"
    if [ ! -s "${DEPTH_FILE}" ]; then
        "${SAMTOOLS}" depth -a -Q 30 -q 30 -b "${NONREP_BED}" "${BAM}" \
            | awk '{sum+=$3; n++} END {
                mean=(n>0?sum/n:0);
                min=int(mean/2);
                if (min<1) min=1;
                max=int(mean*2);
                printf "mean_depth=%.2f\nmin_dp=%d\nmax_dp=%d\n", mean, min, max
            }' > "${DEPTH_FILE}"
    fi
    source "${DEPTH_FILE}"
    echo "Depth ${SAMPLE}: mean=${mean_depth} min=${min_dp} max=${max_dp}"

    CONSENSUS_FQ="${OUTDIR}/consensus/${SAMPLE}_consensus.fastq.gz"
    TMPCONSENSUS="${OUTDIR}/consensus/tmp_regions_${SAMPLE}"
    mkdir -p "${TMPCONSENSUS}"

    if [ ! -s "${CONSENSUS_FQ}" ]; then
        export SAMTOOLS BAM TMPCONSENSUS min_dp
        parallel -j "${SAMPLE_THREADS}" --halt soon,fail=1 --env SAMTOOLS --env BAM --env TMPCONSENSUS --env min_dp \
            'r={}; i=$(printf "%08d" {#}); "${SAMTOOLS}" consensus -A -f fastq --min-MQ 30 --min-BQ 30 -d ${min_dp} -l 0 -r "$r" "${BAM}" | gzip > "${TMPCONSENSUS}/${i}.fastq.gz"' \
            :::: "${NONREP_REGIONS}"
        find "${TMPCONSENSUS}" -name '*.fastq.gz' | sort | xargs zcat | gzip > "${CONSENSUS_FQ}"
        rm -rf "${TMPCONSENSUS}"
    fi

    PSMCFA="${OUTDIR}/psmcfa/${SAMPLE}.psmcfa"
    if [ ! -s "${PSMCFA}" ]; then
        fq2psmcfa -q 30 "${CONSENSUS_FQ}" > "${PSMCFA}"
    fi

    declare -A PARAM_SETS=(
        ["A_default"]="4+25*2+4+6"
        ["B_split2"]="2+2+25*2+4+6"
        ["C_split4"]="1+1+1+1+25*2+4+6"
    )

    for key in "${!PARAM_SETS[@]}"; do
        psmc_out="${OUTDIR}/psmc/${SAMPLE}_${key}.psmc"
        if [ ! -s "${psmc_out}" ]; then
            psmc -N 25 -t ${THETA} -r ${RHO} -p "${PARAM_SETS[$key]}" -o "${psmc_out}" "${PSMCFA}" &
        fi
    done
    wait

    SPLIT_FA="${OUTDIR}/psmcfa/${SAMPLE}_split.psmcfa"
    if [ ! -s "${SPLIT_FA}" ]; then
        splitfa "${PSMCFA}" > "${SPLIT_FA}"
    fi

    for key in "${!PARAM_SETS[@]}"; do
    (
        boot_dir="${OUTDIR}/bootstrap/${key}"
        mkdir -p "${boot_dir}"
        find "${boot_dir}" -name "${SAMPLE}_bs*.psmc" -empty -delete 2>/dev/null || true
        n_done=$(find "${boot_dir}" -name "${SAMPLE}_bs*.psmc" -size +0c 2>/dev/null | wc -l)
        if [ "${n_done}" -lt "${BOOTSTRAP}" ]; then
            pval="${PARAM_SETS[$key]}"
            export pval THETA RHO SPLIT_FA boot_dir SAMPLE
            seq 1 "${BOOTSTRAP}" | /bin/parallel -j "${BOOTSTRAP_THREADS}" --will-cite \
                --env pval --env THETA --env RHO --env SPLIT_FA --env boot_dir --env SAMPLE \
                psmc -N 25 -t "${THETA}" -r "${RHO}" -b -p "${pval}" -o "${boot_dir}/${SAMPLE}_bs{}.psmc" "${SPLIT_FA}"
        fi
    ) &
    done
    wait

    for key in "${!PARAM_SETS[@]}"; do
        combined="${OUTDIR}/psmc/${SAMPLE}_${key}_combined.psmc"
        cat "${OUTDIR}/psmc/${SAMPLE}_${key}.psmc" "${OUTDIR}/bootstrap/${key}/${SAMPLE}_bs"*.psmc > "${combined}" &
    done
    wait

    MU_PER_YEAR=$(python3 -c "print(${MU_PER_GEN} / ${GENERATION_TIME})")
    for key in "${!PARAM_SETS[@]}"; do
    (
        combined="${OUTDIR}/psmc/${SAMPLE}_${key}_combined.psmc"
        plot_prefix="${OUTDIR}/plots/${SAMPLE}_${key}"
        psmc_plot.pl -u "${MU_PER_YEAR}" -g "${GENERATION_TIME}" -n 0 -R -T "${SAMPLE} — setting ${key} (stringent, A. insignis ref)" "${plot_prefix}" "${combined}"
        [ -f "${plot_prefix}.eps" ] && ps2pdf "${plot_prefix}.eps" "${plot_prefix}.pdf"
    ) &
    done
    wait

    echo "Done ${SAMPLE}"
) &
done

wait

# Generate outgroups comparison plot
Rscript "${WD}/scripts/psmc_outgroups_plot.R" \
    "${OUTDIR}/plots" \
    "${MU_PER_GEN}" \
    "${GENERATION_TIME}"

# Generate all-species comparison plot (if comparing with stringent main PSMC)
Rscript "${WD}/scripts/psmc_all_species_plot.R" \
    "${WD}/results/PopGen/PSMC_stringent/plots" \
    "${OUTDIR}/plots" \
    "${MU_PER_GEN}" \
    "${GENERATION_TIME}"

# Generate parameter overlay plot
Rscript "${WD}/scripts/psmc_overlay_params_plot.R" \
    "${WD}/results/PopGen/PSMC_stringent/plots" \
    "${OUTDIR}/plots" \
    "${MU_PER_GEN}" \
    "${GENERATION_TIME}"

echo "Outgroup PSMC stringent (A. insignis ref) complete: ${OUTDIR}"
