#!/usr/bin/env bash
# check_strandedness_all.sh - library type from featureCounts run with -s 0, 1 and 2 on every BAM; the setting
# that assigns the most reads gives the library type. Changes nothing.

set -uo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/00_config.sh"

FC_THREADS="${THREADS_FC:-8}"
MIN_FREE_GB=30

command -v featureCounts >/dev/null 2>&1 || {
    echo "[ERROR] featureCounts not found. conda install -c bioconda subread -y"; exit 1; }

LOCAL_GTF="${REF_LOCAL}/annotation_stringtie.gtf"
if [[ -s "${LOCAL_GTF}" ]]; then
    USE_GTF="${LOCAL_GTF}"
else
    echo "[WARN] Local GTF cache not found at ${LOCAL_GTF}; falling back to H_ROOT (slower)."
    USE_GTF="${GENOME_GTF}"
fi
[[ -s "${USE_GTF}" ]] || { echo "[ERROR] GTF not found: ${USE_GTF}"; exit 1; }

GROUP_ATTR="transcript_id"

BAMSTAGE_ROOT="${C_ROOT}/.tmp_strandcheck_bam"
mkdir -p "${BAMSTAGE_ROOT}"
find "${BAMSTAGE_ROOT}" -maxdepth 1 -name "*.bam" -mmin +60 -delete 2>/dev/null

FCTMP_ROOT="${C_ROOT}/.tmp_strandcheck_fc"
mkdir -p "${FCTMP_ROOT}"
find "${FCTMP_ROOT}" -maxdepth 1 -mmin +60 -exec rm -rf {} \; 2>/dev/null

FCBUCKET_ROOT="${C_ROOT}/.tmp_strandcheck_fcbuckets"
mkdir -p "${FCBUCKET_ROOT}"
rm -rf "${FCBUCKET_ROOT}"/* 2>/dev/null

echo "=================================================================="
echo " STRANDEDNESS - ALL BAMs | reference: ${REF_NAME}"
echo " GTF: ${USE_GTF}   (grouping by ${GROUP_ATTR})"
echo " Aligned dir: ${ALIGN_DIR}"
echo " Method: one sample at a time, BAM staged to C_ROOT before counting"
echo " Note: absolute % are low (multimapping/NoFeatures); RATIOS are the signal."
echo "=================================================================="
printf "%-13s %-9s %12s %12s %12s  %s\n" \
       "Sample" "Label" "s0_unstr" "s1_FR" "s2_RF" "Verdict"
echo "---------------------------------------------------------------------------------"

check_headroom () {
    local need_gb=$(( ($1 / 1073741824) + 2 ))
    local free_gb
    free_gb=$(df --output=avail -BG "${C_ROOT}" 2>/dev/null | tail -1 | tr -dc '0-9')
    if [[ -z "${free_gb}" || "${free_gb}" -lt "${need_gb}" || "${free_gb}" -lt "${MIN_FREE_GB}" ]]; then
        echo "[ERROR] Insufficient C_ROOT space (have ${free_gb:-?}GB, need ~${need_gb}GB) - refusing to copy BAM." >&2
        return 1
    fi
    return 0
}

check_headroom_gb () {
    df --output=avail -BG "${C_ROOT}" 2>/dev/null | tail -1 | tr -dc '0-9'
}

run_fc () {
    local bam="$1" s="$2" out="${FCTMP_ROOT}/fc_$(basename "$1").s${2}"
    local free_gb
    free_gb=$(check_headroom_gb)
    if [[ -z "${free_gb}" || "${free_gb}" -lt "${MIN_FREE_GB}" ]]; then
        echo "[ERROR] C_ROOT space too low before pass s${s} (have ${free_gb:-?}GB, need ${MIN_FREE_GB}GB) - aborting this pass." >&2
        echo 0
        return
    fi
    # -p paired-end; -M -O count multi-mapping and multi-overlapping reads (comparison only)
    featureCounts -p -M -O -s "${s}" -T "${FC_THREADS}" -g "${GROUP_ATTR}" \
        --tmpDir "${FCBUCKET_ROOT}" \
        -a "${USE_GTF}" -o "${out}" "${bam}" >/dev/null 2>&1
    rm -rf "${FCBUCKET_ROOT}"/* 2>/dev/null
    awk '$1=="Assigned"{print $2}' "${out}.summary" 2>/dev/null || echo 0
}

verdict () {
    local s0="$1" s1="$2" s2="$3"
    awk -v s0="$s0" -v s1="$s1" -v s2="$s2" 'BEGIN{
        if (s1+s2 == 0) { print "NO_DATA"; exit }
        # dominance ratios
        r_rf = (s1>0) ? s2/s1 : 999
        r_fr = (s2>0) ? s1/s2 : 999
        if (r_rf >= 3)      print "RF"
        else if (r_fr >= 3) print "FR"
        else {
            # near-equal s1,s2 -> unstranded. Note whether they sum to s0.
            sum = s1 + s2
            ratio = (s0>0) ? sum/s0 : 0
            if (ratio > 0.8 && ratio < 1.25) print "UNSTRANDED"
            else                             print "UNSTRANDED?"
        }
    }'
}

n_unstr=0; n_rf=0; n_fr=0; n_bam=0

while IFS=$'\t' read -r ACC LABEL REP; do
    [[ "${ACC}" =~ ^# || -z "${ACC}" ]] && continue
    SRC_BAM="${ALIGN_DIR}/${ACC}.sorted.bam"
    if [[ ! -f "${SRC_BAM}" ]]; then
        printf "%-13s %-9s %12s %12s %12s  %s\n" "${ACC}" "${LABEL}" "-" "-" "-" "(no BAM)"
        continue
    fi

    LOCAL_BAM="${BAMSTAGE_ROOT}/${ACC}.sorted.bam"
    BAM_SIZE=$(stat -c%s "${SRC_BAM}")
    if ! check_headroom "${BAM_SIZE}"; then
        printf "%-13s %-9s %12s %12s %12s  %s\n" "${ACC}" "${LABEL}" "-" "-" "-" "(SKIPPED: low C_ROOT space)"
        continue
    fi

    cp "${SRC_BAM}" "${LOCAL_BAM}"

    S0=$(run_fc "${LOCAL_BAM}" 0)
    S1=$(run_fc "${LOCAL_BAM}" 1)
    S2=$(run_fc "${LOCAL_BAM}" 2)

    rm -f "${LOCAL_BAM}"

    V=$(verdict "${S0}" "${S1}" "${S2}")
    printf "%-13s %-9s %12s %12s %12s  %s\n" "${ACC}" "${LABEL}" "${S0}" "${S1}" "${S2}" "${V}"
    n_bam=$((n_bam+1))
    case "${V}" in
        RF) n_rf=$((n_rf+1)) ;;
        FR) n_fr=$((n_fr+1)) ;;
        UNSTRANDED*) n_unstr=$((n_unstr+1)) ;;
    esac
done < "${SAMPLE_SHEET}"

rm -rf "${FCTMP_ROOT}" "${FCBUCKET_ROOT}"

echo "---------------------------------------------------------------------------------"
echo " Tally over ${n_bam} BAMs:  UNSTRANDED=${n_unstr}   RF=${n_rf}   FR=${n_fr}"
echo
if (( n_bam > 0 && n_unstr == n_bam )); then
    echo " => ALL samples read as UNSTRANDED. Set STRANDEDNESS=\"unstranded\" in 00_config.sh"
    echo "    and realign without --rna-strandness (StringTie without --rf/--fr)."
elif (( n_rf == n_bam && n_bam > 0 )); then
    echo " => ALL samples read as RF. Keep STRANDEDNESS=\"RF\". No change needed."
else
    echo " => MIXED verdicts. This is the concerning case: libraries may not have been"
    echo "    prepped uniformly. Do not proceed to assembly; investigate per-sample"
    echo "    before choosing a single strandedness for the whole dataset."
fi
echo "=================================================================="
