#!/usr/bin/env bash
# 00_config.sh - settings shared by the pipeline scripts (sourced, not run).
# Set PROJECT_DIR, and REF_NAME (brahmanY or ARSUCD2), before sourcing.
# brahmanY = UOA_Brahman_1 (GCF_003369695.1) plus the Y chromosome CM011803.1 of UOA_Angus_1 (GCA_003369685.2)
# ARSUCD2  = ARS-UCD2.0 (GCF_002263795.3)

export LC_ALL=C
export LANG=C

export PROJECT_NAME="lncRNA_BullSperm_PRJNA976949"
export BIOPROJECT="PRJNA976949"
export CONDA_ENV="TRANSCRIPT"

# C_ROOT: installed tools (FEELnc, CNCI, CPC2, Pfam database, CPAT model) and scratch; H_ROOT: data and results
export PROJECT_DIR="${PROJECT_DIR:?set PROJECT_DIR to the analysis folder}"
export C_ROOT="${C_ROOT:-${PROJECT_DIR}}"
export H_ROOT="${PROJECT_DIR}"

export REF_NAME="${REF_NAME:-brahmanY}"

case "${REF_NAME}" in
    brahmanY) export REF_NEEDS_Y_GRAFT=1 ;;
    ARSUCD2)  export REF_NEEDS_Y_GRAFT=0 ;;
    *) echo "[ERROR] Unknown REF_NAME='${REF_NAME}' (use brahmanY or ARSUCD2)"; return 1 2>/dev/null || exit 1 ;;
esac

export BASE_DIR="${PROJECT_DIR}"
export LOG_DIR="${BASE_DIR}/logs"
export SAMPLE_SHEET="${BASE_DIR}/code/pipeline/sample_sheet.tsv"

export SRA_DIR="${H_ROOT}/results/01_sra"
export SCRATCH_DIR="${C_ROOT}/.tmp_fasterq"

export OUT_ROOT="${H_ROOT}/results"

export ORIG_OUT_ROOT="${OUT_ROOT}"
export FASTQ_DIR="${ORIG_OUT_ROOT}/02_fastq"
export QC_PRE_DIR="${ORIG_OUT_ROOT}/02_qc/pre_trim"
export TRIM_DIR="${ORIG_OUT_ROOT}/03_trimmed"
export QC_POST_DIR="${ORIG_OUT_ROOT}/02_qc/post_trim"

export REF_ROOT="${H_ROOT}/reference"
export REF_DL_DIR="${REF_ROOT}/downloads"
export REF_DIR="${REF_ROOT}/${REF_NAME}"
export GENOME_FA="${REF_DIR}/genome.fa"
export GENOME_GTF="${REF_DIR}/annotation_stringtie.gtf"
export HISAT2_INDEX="${REF_DIR}/hisat2_index/genome"
export KNOWN_SS="${REF_DIR}/known_ss.txt"

# local copy of the reference used by the coding-potential steps
export REF_LOCAL="${C_ROOT}/reference_local/${REF_NAME}"

export ALIGN_DIR="${OUT_ROOT}/04_aligned/${REF_NAME}"
export ASSEMBLY_DIR="${OUT_ROOT}/05_assembly/${REF_NAME}"
export GFFCMP_DIR="${OUT_ROOT}/05b_gffcompare/${REF_NAME}"
export FEELNC_OUT="${FEELNC_OUT:-${OUT_ROOT}/06_feelnc/${REF_NAME}}"
export DE_DIR="${DE_DIR:-${OUT_ROOT}/07_DE/${REF_NAME}}"
export CROSSREF_DIR="${OUT_ROOT}/08_cross_reference"

export ALIGN_WORK="${OUT_ROOT}/.tmp_align"

export FEELNC_DIR="${C_ROOT}/FEELnc"

export THREADS=14
export HISAT2_THREADS=10
export SORT_THREADS=8
export SORT_MEM="512M"

# libraries are unstranded (check_strandedness_all.sh)
export STRANDEDNESS="unstranded"
export READ_LENGTH=150
export MIN_TX_LEN=200

# name of the added Y sequence, written by 03a_build_reference.sh
export Y_SEQ_NAME_FILE="${REF_ROOT}/angus_Y_seqname.txt"

check_conda_env() {
    if [[ "${CONDA_DEFAULT_ENV:-}" != "${CONDA_ENV}" ]]; then
        echo "[ERROR] Wrong conda env. Run: conda activate ${CONDA_ENV}"
        exit 1
    fi
}

check_files_exist() {
    local missing=0
    for f in "$@"; do
        [[ ! -e "$f" ]] && { echo "[ERROR] Not found: $f"; missing=1; }
    done
    [[ $missing -eq 1 ]] && exit 1
}

print_config() {
    echo "------------------------------------------------"
    echo " Project    : ${PROJECT_NAME}"
    echo " Reference  : ${REF_NAME}  (Y graft: ${REF_NEEDS_Y_GRAFT})"
    echo " Threads    : ${THREADS} (hisat2=${HISAT2_THREADS}, sort=${SORT_THREADS})"
    echo " Strand     : ${STRANDEDNESS}"
    echo " Genome FA  : ${GENOME_FA}"
    echo " Known SS   : ${KNOWN_SS}"
    echo " Align out  : ${ALIGN_DIR}"
    echo " C_ROOT free: $(df -h "${C_ROOT}" 2>/dev/null | awk 'NR==2{print $4}')"
    echo " H_ROOT free: $(df -h "${H_ROOT}" 2>/dev/null | awk 'NR==2{print $4}')"
    echo "------------------------------------------------"
}
