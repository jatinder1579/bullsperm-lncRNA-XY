#!/usr/bin/env bash
# cis_gene_join.sh - for each DE lncRNA, its FEELnc best partner gene (isBest = 1), direction, type and distance.

set -uo pipefail

TAB=$(printf '\t')

col_idx () { head -1 "$1" | awk -F'\t' -v w="$2" '{for(i=1;i<=NF;i++) if($i==w){print i;exit}}'; }

RES="${PROJECT_DIR:?}/results"
OUT="qc_report"
mkdir -p "${OUT}"

REPORT="${OUT}/cis_gene_partners.md"
{
echo "# Cis (nearby) gene partners for DE lncRNAs - Y_vs_X, padj<0.05"
echo
echo "Source: FEELnc_classifier.pl output table, isBest==1 rows only (the"
echo "single closest/best-supported reference mRNA partner per lncRNA, where"
echo "one exists within the classification window). No new computation."
echo
} > "${REPORT}"

for REF in brahmanY ARSUCD2; do
    for ARM in multi mono; do
        for ML in 200 100; do
            if [[ "${ARM}" == "multi" ]]; then
                DE_TSV="${RES}/07_DE/${REF}/lncRNA/minlen${ML}/results/Y_vs_X.tsv"
                CLS_TBL="${RES}/06_feelnc/${REF}/minlen${ML}/comparison/lncRNA_intersection.classifier.txt"
            else
                DE_TSV="${RES}/mono_arm/${REF}/07_DE/lncRNA/minlen${ML}/results/Y_vs_X.tsv"
                CLS_TBL="${RES}/mono_arm/${REF}/06_feelnc/minlen${ML}/comparison/lncRNA_intersection.classifier.txt"
            fi

            [[ -s "${DE_TSV}" ]]  || { echo "[SKIP] missing: ${DE_TSV}"; continue; }
            [[ -s "${CLS_TBL}" ]] || { echo "[SKIP] missing: ${CLS_TBL}"; continue; }

            HDR=$(head -1 "${CLS_TBL}")
            case "${HDR}" in
                isBest*lncRNA_gene*lncRNA_transcript*partnerRNA_gene*partnerRNA_transcript*direction*type*distance*subtype*location*) ;;
                *)
                    echo "[WARN] ${CLS_TBL}: header does not match the expected FEELnc"
                    echo "       column layout. Header seen: ${HDR}"
                    echo "       Skipping this file - verify column order before trusting output."
                    continue
                    ;;
            esac

            DE_IDS="${OUT}/.de_ids_${REF}_${ARM}_${ML}.txt"
            IDC=$(col_idx "${DE_TSV}" "transcript_id"); PADJC=$(col_idx "${DE_TSV}" "padj")
            if [[ -z "${IDC}" || -z "${PADJC}" ]]; then
                echo "[ERROR] ${DE_TSV}: header lacks transcript_id/padj -- skipping"; continue
            fi
            awk -F'\t' -v ic="${IDC}" -v pc="${PADJC}" 'NR>1 && $pc!="NA" && $pc!="" && $pc+0<0.05 {print $ic}' "${DE_TSV}" > "${DE_IDS}"
            N_DE=$(wc -l < "${DE_IDS}" | tr -d ' ')

            JOINED="${OUT}/.cis_${REF}_${ARM}_${ML}.tsv"
            awk -F'\t' -v IDS="${DE_IDS}" '
                BEGIN {
                    while ((getline l < IDS) > 0) { gsub(/[ \t\r]/,"",l); if(l!="") want[l]=1 }
                }
                NR==1 { next }  # header
                $1 == 1 && ($3 in want) {
                    # col: 1=isBest 2=lncRNA_gene 3=lncRNA_transcript 4=partnerRNA_gene
                    #      5=partnerRNA_transcript 6=direction 7=type 8=distance 9=subtype 10=location
                    print $3"\t"$4"\t"$6"\t"$7"\t"$8"\t"$9"\t"$10
                }
            ' "${CLS_TBL}" > "${JOINED}"

            N_WITH_PARTNER=$(wc -l < "${JOINED}" | tr -d ' ')

            {
                echo "## ${REF} - ${ARM}-exonic - minlen${ML}"
                echo
                echo "DE lncRNAs: ${N_DE} | with a best cis partner in-window: ${N_WITH_PARTNER} | unclassified (no partner within 100 kb): $((N_DE - N_WITH_PARTNER))"
                echo
                if [[ "${N_WITH_PARTNER}" -gt 0 ]]; then
                    echo "| lncRNA transcript | partner gene | direction | type | distance (bp) | subtype | location |"
                    echo "|---|---|---|---|---|---|---|"
                    sort -t$'\t' -k5,5n "${JOINED}" | while IFS=$'\t' read -r lnc partner dir typ dist sub loc; do
                        echo "| ${lnc} | ${partner} | ${dir} | ${typ} | ${dist} | ${sub} | ${loc} |"
                    done
                fi
                echo
            } >> "${REPORT}"

            echo "[${REF}/${ARM}/min${ML}] DE=${N_DE} with_cis_partner=${N_WITH_PARTNER}"
        done
    done
done

echo
echo "Report: ${REPORT}"
echo
echo "Reminder: 'direction' (sense/antisense) is unreliable for any transcript"
echo "lacking strand information - this is a"
echo "property of the unstranded library, not of this join. Treat 'type=genic'"
echo "with the same caution; 'type=intergenic' is not strand-dependent."
