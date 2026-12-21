#!/usr/bin/env bash
# proteome_gene_lookup.sh - for each candidate gene of the proteomic list: presence in each annotation, assembled
# transcripts, whether tested and DE (any transcript), and cis-partner links. Table S28.

set -uo pipefail

PROJ="${PROJECT_DIR:?}"
declare -A GTF=(
    [brahmanY]="${PROJECT_DIR:?}/reference/brahmanY/annotation_stringtie.gtf"
    [ARSUCD2]="${PROJECT_DIR:?}/reference/ARSUCD2/annotation_stringtie.gtf"
)
OUT="qc_report"
mkdir -p "${OUT}"

declare -A ALIASES=(
    [ADAM2]="ADAM2"
    [ATP11C]="ATP11C"
    [DSG1]="DSG1 DG1"
    [MCT1]="SLC16A1 MCT1"
    [PMCA4]="ATP2B4 PMCA4"
    [AKAP3]="AKAP3"
    [CALM]="CALM1 CALM2 CALM3 CALM"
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
echo " STEP 0: verify every input file exists BEFORE searching anything"
echo "=================================================================="
ABORT=0
for ref in brahmanY ARSUCD2; do
    [[ -s "${GTF[$ref]}" ]] && echo "[OK] ${ref} GTF: ${GTF[$ref]}" \
                             || { echo "[MISSING] ${ref} GTF: ${GTF[$ref]}"; ABORT=1; }
done

declare -A MRNA_DE MRNA_RAW
for ref in brahmanY ARSUCD2; do
    mapfile -t de  < <(find "${PROJ}/results/07_DE/${ref}/mRNA" -name 'Y_vs_X.tsv' -path '*/results/*' 2>/dev/null | sort)
    mapfile -t raw < <(find "${PROJ}/results/07_DE/${ref}/mRNA" -name 'raw_counts_mRNA.tsv' -path '*/normalized/*' 2>/dev/null | sort)
    MRNA_DE[$ref]="${de[*]:-}"
    MRNA_RAW[$ref]="${raw[*]:-}"
    echo "[OK] ${ref}: found ${#de[@]} DE result file(s), ${#raw[@]} raw-count file(s)"
    if [[ "${#de[@]}" -eq 0 || "${#raw[@]}" -eq 0 ]]; then
        echo "[MISSING] ${ref}: expected DE/raw-count files not found"; ABORT=1
    fi
done

CIS_TSV="${OUT}/cis_pair_concordance.tsv"
if [[ ! -s "${CIS_TSV}" ]]; then
    ALT=$(find . -maxdepth 3 -name 'cis_pair_concordance.tsv' 2>/dev/null | head -1)
    if [[ -n "${ALT}" ]]; then
        echo "[NOTE] not at expected path (${CIS_TSV}), found instead: ${ALT}"
        CIS_TSV="${ALT}"
    fi
fi
[[ -s "${CIS_TSV}" ]] && echo "[OK] cis-partner table: ${CIS_TSV}" \
                       || echo "[NOTE] cis_pair_concordance.tsv not found under $(pwd) (searched 3 levels deep)."\
"                          Run this script from PROJECT_DIR (qc_report/ is a relative path)."

if [[ -s "${CIS_TSV}" ]]; then
    cis_hdr_check=$(head -1 "${CIS_TSV}")
    if ! echo "${cis_hdr_check}" | tr '\t' '\n' | grep -qx "partner_gene"; then
        echo "[ABORT] ${CIS_TSV} exists but has no 'partner_gene' column."
        echo "        Header found: ${cis_hdr_check}"
        echo "        The cis-partner check matches by gene symbol against this"
        echo "        column specifically -- without it, every gene would"
        echo "        report NO, which would look like a real null."
        exit 1
    fi
    echo "[OK] cis-partner table has the expected 'partner_gene' column."
fi

if [[ "${ABORT}" -eq 1 ]]; then
    echo
    echo "[ABORT] required inputs missing for at least one reference -- fix paths"
    echo "        above before proceeding."
    exit 1
fi

echo
echo "=================================================================="
echo " STEP 1: probe -- confirm the search mechanism works, PER REFERENCE"
echo "=================================================================="
for ref in brahmanY ARSUCD2; do
    probe_tids=$(grep -iwE 'gene_name "TSNARE1"|gene "TSNARE1"' "${GTF[$ref]}" 2>/dev/null \
                 | grep -oE 'transcript_id "[^"]+"' | sed 's/transcript_id "//;s/"//' | sort -u)
    if [[ -z "${probe_tids}" ]]; then
        echo "[ABORT] ${ref}: probe gene TSNARE1 not found in ${GTF[$ref]}."
        exit 1
    fi
    probe_hit=0
    for f in ${MRNA_RAW[$ref]}; do
        for t in ${probe_tids}; do
            if grep -qF "${t}" "${f}" 2>/dev/null; then probe_hit=1; break 2; fi
        done
    done
    if [[ "${probe_hit}" -eq 0 ]]; then
        echo "[ABORT] ${ref}: TSNARE1 found in its own GTF but none of its"
        echo "        transcripts appear in its own raw-count file(s): ${MRNA_RAW[$ref]}"
        echo "        Inspect: head -3 <one of the files above>"
        exit 1
    fi
    echo "[OK] ${ref}: probe passed -- TSNARE1 -> own GTF -> own raw counts, verified."
done
echo "Search mechanism verified end-to-end for BOTH references before touching real candidates."

echo
echo "=================================================================="
echo " STEP 2: gene -> transcript_id -> raw counts -> DE -> cis-partner"
echo "         (each reference checked independently, never cross-matched)"
echo "=================================================================="
RESULT="${OUT}/proteome_gene_lookup.tsv"
echo -e "gene\treference\tmatched_alias\ttranscript_id\tin_raw_counts\tin_DE_table\tDE_padj\tDE_log2FC_shrunk\tdirection\tis_cis_partner\traw_counts_if_untested" > "${RESULT}"

for gene in "${!ALIASES[@]}"; do
    GENE_ANY_RAW=0; GENE_ANY_DE=0; GENE_ANY_CIS=0; GENE_BEST_PADJ="NA"; GENE_BEST_LFC="NA"; GENE_BEST_DIR="NA"; GENE_ANY_GTF=0
    for ref in brahmanY ARSUCD2; do
        all_tids=""
        matched_alias=""
        for alias in ${ALIASES[$gene]}; do
            tids=$(grep -iwE "gene_name \"${alias}\"|gene \"${alias}\"" "${GTF[$ref]}" 2>/dev/null \
                   | grep -oE 'transcript_id "[^"]+"' | sed 's/transcript_id "//;s/"//' | sort -u)
            if [[ -n "${tids}" ]]; then
                all_tids="${all_tids} ${tids}"
                [[ -z "${matched_alias}" ]] && matched_alias="${alias}"
            fi
        done
        all_tids=$(echo "${all_tids}" | tr ' ' '\n' | sed '/^$/d' | sort -u)

        if [[ -z "${all_tids}" ]]; then
            echo -e "${gene}\t${ref}\tNONE\tNONE\tNO\tNO\tNA\tNA\tNA\tNO\tNA" >> "${RESULT}"
            continue
        fi
        GENE_ANY_GTF=1

        for t in ${all_tids}; do
            in_raw="NO"
            for f in ${MRNA_RAW[$ref]}; do
                if awk -F'\t' -v t="${t}" '$1==t{found=1; exit} END{exit !found}' "${f}" 2>/dev/null; then in_raw="YES"; GENE_ANY_RAW=1; break; fi
            done

            in_de="NO"; padj="NA"; lfc="NA"; dir="NA"
            for f in ${MRNA_DE[$ref]}; do
                line=$(awk -F'\t' -v t="${t}" '$1==t{print; exit}' "${f}" 2>/dev/null)
                if [[ -n "${line}" ]]; then
                    in_de="YES"; GENE_ANY_DE=1
                    hdr=$(head -1 "${f}")
                    lfc_col=$(echo "${hdr}" | awk -F'\t' '{for(i=1;i<=NF;i++) if($i=="log2FoldChange_shrunk") print i}')
                    padj_col=$(echo "${hdr}" | awk -F'\t' '{for(i=1;i<=NF;i++) if($i=="padj") print i}')
                    padj=$(echo "${line}" | awk -F'\t' -v c="${padj_col}" '{print $c}')
                    lfc=$(echo "${line}" | awk -F'\t' -v c="${lfc_col}" '{print $c}')
                    dir="?"
                    if [[ -n "${lfc}" ]]; then
                        dir=$(awk -v x="${lfc}" 'BEGIN{print (x+0>0) ? "higher_in_Y_sperm" : "higher_in_X_sperm"}')
                    fi
                    if [[ -n "${padj}" && "${padj}" != "NA" ]]; then
                        take=0
                        if [[ "${GENE_BEST_PADJ}" == "NA" ]]; then
                            take=1
                        else
                            take=$(awk -v a="${padj}" -v b="${GENE_BEST_PADJ}" \
                                     'BEGIN{print (a+0 < b+0) ? 1 : 0}')
                        fi
                        if [[ "${take}" -eq 1 ]]; then
                            GENE_BEST_PADJ="${padj}"
                            GENE_BEST_LFC="${lfc}"
                            GENE_BEST_DIR="${dir}"
                        fi
                    fi
                fi
            done

            in_cis="NO"
            if [[ -s "${CIS_TSV}" ]]; then
                cis_hdr=$(head -1 "${CIS_TSV}")
                pg_col=$(echo "${cis_hdr}" | awk -F'\t' '{for(i=1;i<=NF;i++) if($i=="partner_gene") print i}')
                if [[ -n "${pg_col}" ]]; then
                    for alias in ${ALIASES[$gene]}; do
                        if awk -F'\t' -v c="${pg_col}" -v g="${alias}" 'NR>1 && $c==g {found=1} END{exit !found}' "${CIS_TSV}" 2>/dev/null; then
                            in_cis="YES"; GENE_ANY_CIS=1
                            break
                        fi
                    done
                fi
            fi

            raw_counts_line="NA"
            if [[ "${in_de}" == "NO" ]]; then
                for f in ${MRNA_RAW[$ref]}; do
                    l=$(awk -F'\t' -v t="${t}" '$1==t{print; exit}' "${f}" 2>/dev/null | cut -f2- | tr '\t' ',')
                    [[ -n "${l}" ]] && raw_counts_line="${l}"
                done
            fi

            echo -e "${gene}\t${ref}\t${matched_alias}\t${t}\t${in_raw}\t${in_de}\t${padj}\t${lfc}\t${dir}\t${in_cis}\t${raw_counts_line}" >> "${RESULT}"
        done
    done

    if [[ "${GENE_ANY_GTF}" -eq 0 ]]; then
        tag="[NO GTF MATCH]"
    else
        tag="[EXPRESSED]"
        [[ "${GENE_ANY_RAW}" -eq 0 ]] && tag="[NOT EXPRESSED]"
        [[ "${GENE_ANY_DE}" -eq 1 ]] && tag="${tag} [DE, padj=${GENE_BEST_PADJ}, LFC=${GENE_BEST_LFC} (${GENE_BEST_DIR})]"
        [[ "${GENE_ANY_CIS}" -eq 1 ]] && tag="${tag} [CIS-PARTNER]"
    fi
    echo "${tag} ${gene}"
done

echo
echo "=================================================================="
echo " SUMMARY (per gene, aggregated across both references)"
echo "=================================================================="
echo "Full per-transcript, per-reference table: ${RESULT}"
awk -F'\t' 'NR>1 {
    g[$1]=1
    if ($4!="NONE") ingtf[$1]=1
    if ($5=="YES") raw[$1]=1
    if ($6=="YES") de[$1]=1
    if ($10=="YES") cis[$1]=1
}
END {
    n=0; ng=0; nr=0; nd=0; nc=0
    for (x in g) {
        n++
        if (x in ingtf) ng++
        if (x in raw) nr++
        if (x in de) nd++
        if (x in cis) nc++
    }
    printf "  %d genes checked | %d matched in >=1 GTF | %d expressed in >=1 ref | %d in DE table in >=1 ref | %d cis-partners in >=1 ref\n", n, ng, nr, nd, nc
}' "${RESULT}"

echo
echo "=================================================================="
echo " GENES EXPRESSED BUT NEVER TESTED (raw counts shown for inspection)"
echo "=================================================================="
awk -F'\t' 'NR>1 && $5=="YES" && $6=="NO" {print}' "${RESULT}" | while IFS=$'\t' read -r gene ref alias tid inraw inde padj lfc dir cis rawline; do
    echo "${gene} (${ref}, ${tid}): ${rawline}"
done
echo "(if raw counts above are consistently low across samples, this supports"
echo " the low-count prefilter as the reason these were never DE-tested --"
echo " compare against the mRNA prefilter threshold of >=10 counts in >=3 samples)"
