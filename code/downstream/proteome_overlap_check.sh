#!/usr/bin/env bash
# proteome_overlap_check.sh - whether the 15 candidate genes of Pinto-Pinho et al. (2025) appear in the DE mRNA
# tables or the cis-partner tables.

set -uo pipefail

RES="${RES:-${PROJECT_DIR:?}/results}"
OUT="qc_report"
mkdir -p "${OUT}"

declare -A ALIASES=(
    [ADAM2]="ADAM2"
    [ATP11C]="ATP11C ATP11c"
    [DSG1]="DSG1 DG1"
    [MCT1]="MCT1 SLC16A1"
    [PMCA4]="PMCA4 ATP2B4"
    [AKAP3]="AKAP3"
    [CALM]="CALM CALM1 CALM2 CALM3"
    [FUNDC2]="FUNDC2"
    [GAPDHS]="GAPDHS"
    [ODF2]="ODF2"
    [SPACA1]="SPACA1"
    [TUBB4B]="TUBB4B"
    [DSP]="DSP"
    [ATP5F1B]="ATP5F1B ATP5B"
    [ABCA14]="ABCA14"
)

echo "=================================================================="
echo " STEP 1: do the target files actually exist?"
echo "=================================================================="
FOUND_MRNA=0
FOUND_CIS=0
mapfile -t MRNA_FILES < <(find "${RES}/07_DE" -path '*/mRNA/*/results/Y_vs_X.tsv' 2>/dev/null | sort)
if [[ "${#MRNA_FILES[@]}" -eq 0 ]]; then
    echo "[PROBLEM] No mRNA Y_vs_X.tsv files found under ${RES}/07_DE"
    echo "          Expected pattern: */mRNA/*/results/Y_vs_X.tsv"
    echo "          Actual tree (2 levels under 07_DE):"
    find "${RES}/07_DE" -maxdepth 2 -type d 2>/dev/null | sed 's/^/            /'
else
    FOUND_MRNA=1
    echo "[OK] found ${#MRNA_FILES[@]} mRNA DE file(s):"
    printf '       %s\n' "${MRNA_FILES[@]}"
fi

echo
CIS_TSV="${OUT}/cis_pair_concordance.tsv"
CIS_MD="${OUT}/cis_gene_partners.md"
if [[ -s "${CIS_TSV}" ]]; then
    FOUND_CIS=1
    echo "[OK] found ${CIS_TSV}"
else
    echo "[PROBLEM] ${CIS_TSV} not found or empty"
fi
if [[ -s "${CIS_MD}" ]]; then
    echo "[OK] found ${CIS_MD} (has the full partner table, not just concordant pairs)"
else
    echo "[NOTE] ${CIS_MD} not found -- will skip this source"
fi

if [[ "${FOUND_MRNA}" -eq 0 && "${FOUND_CIS}" -eq 0 ]]; then
    echo
    echo "[ABORT] No input files found at all. Fix RES= or run from the project"
    echo "        root before re-running. A null result under these conditions"
    echo "        would be meaningless -- nothing was actually searched."
    exit 1
fi

echo
echo "=================================================================="
echo " STEP 2: do the assumed column names actually exist?"
echo "=================================================================="
COL_OK=1
if [[ "${FOUND_MRNA}" -eq 1 ]]; then
    HDR=$(head -1 "${MRNA_FILES[0]}")
    echo "mRNA DE header: ${HDR}"
    for want in transcript_id padj; do
        if echo "${HDR}" | tr '\t' '\n' | grep -qx "${want}"; then
            echo "  [OK] column '${want}' present"
        else
            echo "  [PROBLEM] column '${want}' not found; the gene search would match nothing"
            COL_OK=0
        fi
    done
fi
if [[ "${FOUND_CIS}" -eq 1 ]]; then
    HDR=$(head -1 "${CIS_TSV}")
    echo "cis_pair_concordance.tsv header: ${HDR}"
fi
echo
if [[ "${COL_OK}" -eq 0 ]]; then
    echo "[PROBLEM] At least one assumed column is missing -- the ORIGINAL"
    echo "          grep failure is likely explained by this, not by the genes"
    echo "          being truly absent. Inspect the header above and fix the"
    echo "          column names in this script before trusting any result below."
fi

echo
echo "=================================================================="
echo " STEP 3: symbol probe -- is ANY gene symbol present in these files at all?"
echo "=================================================================="
PROBE_GENES="TSNARE1 ATP2B3 GPR50 PCSK6 BCORL1"
echo "Probing for known-present genes (from our own concordant-pair list): ${PROBE_GENES}"
PROBE_HIT=0
for g in ${PROBE_GENES}; do
    if [[ "${FOUND_CIS}" -eq 1 ]] && grep -qiw "${g}" "${CIS_TSV}" 2>/dev/null; then
        echo "  [OK] '${g}' found in ${CIS_TSV} -- search mechanism works"
        PROBE_HIT=1
        break
    fi
done
if [[ "${PROBE_HIT}" -eq 0 ]]; then
    echo "  [PROBLEM] none of the probe genes were found either."
    echo "            This means the search mechanism itself is failing --"
    echo "            not that the proteome candidate genes are genuinely absent."
    echo "            Check file paths/encoding before proceeding."
fi

echo
echo "=================================================================="
echo " STEP 4: actual search, case-insensitive, all aliases"
echo "=================================================================="
RESULT_TSV="${OUT}/proteome_overlap_check.tsv"
echo -e "candidate_gene\talias_matched\tsource_file\tcontext_line" > "${RESULT_TSV}"

TOTAL_HITS=0
for gene in "${!ALIASES[@]}"; do
    aliases="${ALIASES[$gene]}"
    HIT_THIS_GENE=0
    for alias in ${aliases}; do
        if [[ "${FOUND_MRNA}" -eq 1 ]]; then
            for f in "${MRNA_FILES[@]}"; do
                line=$(grep -iw "${alias}" "${f}" 2>/dev/null | head -3)
                if [[ -n "${line}" ]]; then
                    while IFS= read -r l; do
                        echo -e "${gene}\t${alias}\t${f}\t${l}" >> "${RESULT_TSV}"
                    done <<< "${line}"
                    HIT_THIS_GENE=1
                fi
            done
        fi
        for f in "${CIS_TSV}" "${CIS_MD}"; do
            [[ -s "${f}" ]] || continue
            line=$(grep -iw "${alias}" "${f}" 2>/dev/null | head -3)
            if [[ -n "${line}" ]]; then
                while IFS= read -r l; do
                    echo -e "${gene}\t${alias}\t${f}\t${l}" >> "${RESULT_TSV}"
                done <<< "${line}"
                HIT_THIS_GENE=1
            fi
        done
    done
    if [[ "${HIT_THIS_GENE}" -eq 1 ]]; then
        echo "[HIT] ${gene} (aliases: ${aliases})"
        TOTAL_HITS=$((TOTAL_HITS+1))
    else
        echo "[ null ] ${gene} (aliases: ${aliases}) -- not found in any source"
    fi
done

echo
echo "=================================================================="
echo " SUMMARY"
echo "=================================================================="
echo "  ${TOTAL_HITS} / ${#ALIASES[@]} candidate genes found in at least one source"
echo "  Full hit table: ${RESULT_TSV}"
echo
if [[ "${TOTAL_HITS}" -eq 0 && "${COL_OK}" -eq 1 && "${PROBE_HIT}" -eq 1 ]]; then
    echo "  All diagnostics passed (files exist, columns exist, search mechanism"
    echo "  works on known genes) and STILL zero hits -- this is now a genuine"
    echo "  null result, not a search artifact. Worth checking whether these 15"
    echo "  genes are even present as ANY transcript in your annotation (they"
    echo "  might be absent from the GTF entirely, or filtered out upstream of"
    echo "  the DE tables, e.g. by the mRNA low-count prefilter)."
elif [[ "${TOTAL_HITS}" -eq 0 ]]; then
    echo "  Zero hits, but at least one diagnostic above FAILED (see STEP 2/3)."
    echo "  Do not treat this as a genuine null -- fix the flagged problem first."
fi
