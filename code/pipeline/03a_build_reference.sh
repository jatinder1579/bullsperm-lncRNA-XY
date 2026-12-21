#!/usr/bin/env bash
# 03a_build_reference.sh - downloads and builds one reference (REF_NAME): genome.fa, annotation_stringtie.gtf,
# HISAT2 index and known splice sites. For brahmanY the Y chromosome of UOA_Angus_1 is added to UOA_Brahman_1.

set -euo pipefail
SECONDS=0
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/00_config.sh"
check_conda_env
print_config

LOG="${LOG_DIR}/03a_build_reference_${REF_NAME}_$(date +%Y%m%d_%H%M%S).log"
mkdir -p "${LOG_DIR}" "${REF_DIR}/hisat2_index" "${REF_DL_DIR}"

log(){ echo "[$(date +%H:%M:%S)] $*" | tee -a "${LOG}"; }

BRAHMAN_ACC="GCF_003369695.1"
ANGUS_ACC="GCA_003369685.2"
ARSUCD2_ACC="GCF_002263795.3"

dl_genome () {
    local acc="$1" dest="$2"
    mkdir -p "${dest}"
    if [[ -f "${dest}/.download_ok" ]]; then
        log "[SKIP] ${acc} already downloaded + verified in ${dest}"
        return 0
    fi
    local zip="${dest}/${acc}.zip"
    local max=8 attempt=0
    while (( attempt < max )); do
        attempt=$((attempt+1))
        log "[DL] ${acc} attempt ${attempt}/${max} (genome + gff3)"
        [[ -f "${zip}" ]] && rm -f "${zip}"
        if datasets download genome accession "${acc}" \
                --include genome,gff3,gtf \
                --filename "${zip}" 2>&1 | tee -a "${LOG}"; then
            if unzip -tq "${zip}" >/dev/null 2>&1; then
                ( cd "${dest}" && unzip -o "${acc}.zip" >/dev/null )
                touch "${dest}/.download_ok"
                log "[DL] ${acc} verified + extracted"
                return 0
            else
                log "[WARN] ${acc} zip failed integrity check (truncated) - retrying"
            fi
        else
            log "[WARN] ${acc} download exited non-zero (connection drop?) - retrying"
        fi
        sleep $(( attempt < 5 ? attempt*15 : 60 ))
    done
    log "[ERROR] ${acc} failed after ${max} attempts - check connection, re-run script"
    return 1
}

find_fna () { find "$1/ncbi_dataset/data/${2}" -maxdepth 1 -name '*.fna' | head -1; }
find_gff () { find "$1/ncbi_dataset/data/${2}" -maxdepth 1 -name '*.gff*'  | head -1; }
find_gtf () { find "$1/ncbi_dataset/data/${2}" -maxdepth 1 -name '*.gtf'   | head -1; }

make_stringtie_gtf () {
    local in_gtf="$1" in_gff="$2" out_gtf="$3"
    if [[ -n "${in_gtf}" && -s "${in_gtf}" ]]; then
        log "[GTF] Using NCBI genomic.gtf (attributes preserved): ${in_gtf}"
        grep -v 'transcript_id "";' "${in_gtf}" > "${out_gtf}"
    else
        log "[WARN] No NCBI .gtf found - falling back to gffread -T on ${in_gff}"
        log "[WARN] gffread DROPS transcript_biotype; Stages 5 and 7 will fail."
        log "[WARN] Re-download with:  datasets download genome accession <ACC> --include gtf"
        # used only when no NCBI GTF is available: GFF3 to GTF
        gffread "${in_gff}" -T -o "${out_gtf}.raw"
        grep -v 'transcript_id "";' "${out_gtf}.raw" > "${out_gtf}"
        rm -f "${out_gtf}.raw"
    fi
    local n; n=$(awk -F'\t' '$3=="transcript"' "${out_gtf}" | wc -l)
    log "[GTF] ${out_gtf}: ${n} transcripts"
    local miss=0
    for attr in gene_id transcript_id transcript_biotype; do
        if ! grep -q "${attr} \"" "${out_gtf}"; then
            log "[ERROR] GTF is missing required attribute: ${attr}"; miss=1
        fi
    done
    if (( miss )); then
        log "[ERROR] Downstream (featureCounts / FEELnc / Stage 7) will fail."
        log "        Diagnose: REF_NAME=${REF_NAME} bash check_gtf_attrs.sh"
        return 1
    fi
    log "[GTF] attribute check passed (gene_id, transcript_id, transcript_biotype)"
}

if [[ "${REF_NAME}" == "brahmanY" ]]; then
    B_DIR="${REF_DL_DIR}/brahman"; A_DIR="${REF_DL_DIR}/angus"
    dl_genome "${BRAHMAN_ACC}" "${B_DIR}"
    dl_genome "${ANGUS_ACC}"   "${A_DIR}"

    B_FNA=$(find_fna "${B_DIR}" "${BRAHMAN_ACC}")
    B_GFF=$(find_gff "${B_DIR}" "${BRAHMAN_ACC}")
    A_FNA=$(find_fna "${A_DIR}" "${ANGUS_ACC}")
    log "[REF] Brahman FASTA: ${B_FNA}"
    log "[REF] Brahman GFF  : ${B_GFF}"
    log "[REF] Angus  FASTA: ${A_FNA}"

    if [[ -z "${B_GFF}" || ! -s "${B_GFF}" ]]; then
        echo "[ERROR] No annotation (GFF) found for ${BRAHMAN_ACC}."
        echo "        GenBank (GCA) assemblies often lack annotation - use the RefSeq"
        echo "        (GCF) accession. Contents downloaded:"
        find "${B_DIR}/ncbi_dataset" -type f | sed 's/^/          /'
        exit 1
    fi
    if [[ -z "${B_FNA}" || ! -s "${B_FNA}" ]]; then
        echo "[ERROR] No genome FASTA found for ${BRAHMAN_ACC} in ${B_DIR}"; exit 1
    fi

    log "[Y] Resolving Angus Y sequence name..."
    Y_HDR=$(grep -i "^>.*chromosome Y" "${A_FNA}" | head -1 || true)
    if [[ -z "${Y_HDR}" ]]; then
        A_REPORT=$(find "${A_DIR}" -name '*assembly_report.txt' | head -1 || true)
        log "[Y] No 'chromosome Y' header in FASTA; check report: ${A_REPORT}"
        [[ -n "${A_REPORT}" ]] && grep -i -E "\bY\b|chromosome Y" "${A_REPORT}" | tee -a "${LOG}" || true
        echo "[ERROR] Could not auto-resolve Angus Y name. Inspect the FASTA headers:"
        echo "        grep '>' ${A_FNA} | head -40"
        exit 1
    fi
    Y_SEQ_NAME=$(echo "${Y_HDR}" | sed 's/^>//' | awk '{print $1}')
    echo "${Y_SEQ_NAME}" > "${Y_SEQ_NAME_FILE}"
    log "[Y] Angus Y sequence name = ${Y_SEQ_NAME}  (recorded in ${Y_SEQ_NAME_FILE})"

    log "[Y] Extracting Y contig with samtools faidx"
    samtools faidx "${A_FNA}"
    samtools faidx "${A_FNA}" "${Y_SEQ_NAME}" > "${REF_DIR}/angus_Y.fa"
    local_ylen=$(grep -v '>' "${REF_DIR}/angus_Y.fa" | tr -d '\n' | wc -c)
    log "[Y] Extracted Y length: ${local_ylen} bp"

    log "[GRAFT] cat brahman + angus_Y -> genome.fa"
    cat "${B_FNA}" "${REF_DIR}/angus_Y.fa" > "${GENOME_FA}"
    samtools faidx "${GENOME_FA}"
    log "[GRAFT] Confirming Y present in grafted genome:"
    if ! grep -q "^${Y_SEQ_NAME}[[:space:]]" "${GENOME_FA}.fai"; then
        log "[ERROR] Y sequence ${Y_SEQ_NAME} ABSENT from ${GENOME_FA}.fai"
        log "        The Y graft failed; stopping."
        exit 1
    fi
    log "[GRAFT] Y contig ${Y_SEQ_NAME} confirmed in .fai"

    B_GTF=$(find_gtf "${B_DIR}" "${BRAHMAN_ACC}")
    log "[REF] Brahman NCBI GTF: ${B_GTF:-<none>}"
    make_stringtie_gtf "${B_GTF}" "${B_GFF}" "${GENOME_GTF}"

elif [[ "${REF_NAME}" == "ARSUCD2" ]]; then
    T_DIR="${REF_DL_DIR}/arsucd2"
    dl_genome "${ARSUCD2_ACC}" "${T_DIR}"
    T_FNA=$(find_fna "${T_DIR}" "${ARSUCD2_ACC}")
    T_GFF=$(find_gff "${T_DIR}" "${ARSUCD2_ACC}")
    T_GTF=$(find_gtf "${T_DIR}" "${ARSUCD2_ACC}")
    log "[REF] ARS-UCD2.0 FASTA: ${T_FNA}"
    log "[REF] ARS-UCD2.0 GFF  : ${T_GFF}"
    log "[REF] ARS-UCD2.0 GTF  : ${T_GTF:-<none>}"

    if [[ -z "${T_FNA}" || ! -s "${T_FNA}" ]]; then
        echo "[ERROR] No genome FASTA found for ${ARSUCD2_ACC} in ${T_DIR}"; exit 1
    fi
    if [[ -z "${T_GFF}" || ! -s "${T_GFF}" ]]; then
        echo "[ERROR] No annotation found for ${ARSUCD2_ACC}"
        find "${T_DIR}/ncbi_dataset" -type f | sed 's/^/          /'; exit 1
    fi

    cp "${T_FNA}" "${GENOME_FA}"
    samtools faidx "${GENOME_FA}"
    log "[CHECK] Sex chromosomes present in ARS-UCD2.0:"
    grep -i -E "^>.*chromosome (X|Y)" "${T_FNA}" | tee -a "${LOG}" || \
        log "[WARN] X/Y not found by header text - verify seq names in ${GENOME_FA}.fai"

    make_stringtie_gtf "${T_GTF}" "${T_GFF}" "${GENOME_GTF}"
fi

if compgen -G "${HISAT2_INDEX}.*.ht2" > /dev/null; then
    log "[SKIP] HISAT2 index already present: ${HISAT2_INDEX}"
else
    # HISAT2 index of genome.fa
    log "[INDEX] hisat2-build -p ${THREADS} ${GENOME_FA}"
    hisat2-build -p "${THREADS}" "${GENOME_FA}" "${HISAT2_INDEX}" 2>&1 | tee -a "${LOG}"
fi

if [[ -s "${KNOWN_SS}" ]]; then
    log "[SKIP] known_ss.txt already present: ${KNOWN_SS}"
else
    # splice sites from the annotation, passed to HISAT2
    log "[SS] hisat2_extract_splice_sites.py ${GENOME_GTF} > known_ss.txt"
    hisat2_extract_splice_sites.py "${GENOME_GTF}" > "${KNOWN_SS}"
    log "[SS] $(wc -l < "${KNOWN_SS}") splice sites extracted"
fi

log "============================================================"
log " REFERENCE ${REF_NAME} BUILD COMPLETE"
log " genome.fa        : ${GENOME_FA}"
log " annotation GTF   : ${GENOME_GTF}"
log " hisat2 index     : ${HISAT2_INDEX}"
log " known_ss.txt     : ${KNOWN_SS}"
[[ "${REF_NAME}" == "brahmanY" ]] && log " Angus Y name     : $(cat "${Y_SEQ_NAME_FILE}")"
log " Elapsed          : $((SECONDS/60)) min"
log "============================================================"
