#!/usr/bin/env bash
# sexlinked_mrna_enrichment.sh - 2x2 counts of X-, Y- and sex-linked transcripts among DE and non-DE tested mRNAs,
# for sexlinked_mrna_fisher.R. Run from PROJECT_DIR.

set -uo pipefail
TAB=$(printf '\t')

RES="${PROJECT_DIR:?}/results"
OUT="qc_report"
mkdir -p "${OUT}"

# X and Y sequence names: brahmanY NC_040105.1 / CM011803.1 (added Angus Y), ARSUCD2 NC_037357.1 / NC_082638.1
BRAHMANY_X="NC_040105.1"; BRAHMANY_Y="CM011803.1"
ARSUCD2_X="NC_037357.1";  ARSUCD2_Y="NC_082638.1"

col_idx () { head -1 "$1" | awk -F'\t' -v w="$2" '{for(i=1;i<=NF;i++) if($i==w){print i;exit}}'; }

TSV="${OUT}/sexlinked_mrna_counts.tsv"
echo -e "ref\tminlen\tclass\tDE_on\tDE_off\tnotDE_on\tnotDE_off\tDE_on_class\tDE_total\tBG_on_class\tBG_total\tpct_DE\tpct_BG" > "${TSV}"

echo "=================================================================="
echo " Sex-linked mRNA representation among DE genes"
echo "=================================================================="

for REF in brahmanY ARSUCD2; do
    if [[ "${REF}" == "brahmanY" ]]; then XACC="${BRAHMANY_X}"; YACC="${BRAHMANY_Y}"
    else XACC="${ARSUCD2_X}"; YACC="${ARSUCD2_Y}"; fi

    for ML in 200 100; do
        DE_TSV="${RES}/07_DE/${REF}/mRNA/minlen${ML}/results/Y_vs_X.tsv"
        GTF="${RES}/05b_gffcompare/${REF}/minlen${ML}/gffcmp.annotated.gtf"
        [[ -s "${DE_TSV}" && -s "${GTF}" ]] || { echo "[SKIP] ${REF} min${ML}: missing input"; continue; }

        IDC=$(col_idx "${DE_TSV}" "transcript_id"); PADJ=$(col_idx "${DE_TSV}" "padj")
        [[ -n "${IDC}" && -n "${PADJ}" ]] || { echo "[ERROR] ${DE_TSV}: header lacks transcript_id/padj"; continue; }

        CHR="${OUT}/.sx_chr_${REF}_${ML}.tsv"
        awk -F'\t' 'match($9,/transcript_id "[^"]+"/){
            t=substr($9,RSTART+15,RLENGTH-16); print t"\t"$1 }' "${GTF}" | sort -u -k1,1 > "${CHR}"

        BGID="${OUT}/.sx_bg_${REF}_${ML}.txt"
        DEID="${OUT}/.sx_de_${REF}_${ML}.txt"
        awk -F'\t' -v ic="${IDC}" -v pc="${PADJ}" 'NR>1 && $pc!="NA" && $pc!=""{print $ic}' "${DE_TSV}" | sort -u > "${BGID}"
        awk -F'\t' -v ic="${IDC}" -v pc="${PADJ}" 'NR>1 && $pc!="NA" && $pc!="" && $pc+0<0.05{print $ic}' "${DE_TSV}" | sort -u > "${DEID}"

        counts () {
            join -t "${TAB}" -1 1 -2 1 <(sort -u "$1") "${CHR}" 2>/dev/null \
            | awk -F'\t' -v X="${XACC}" -v Y="${YACC}" '
                { if($2==Y) y++; else if($2==X) x++; else a++ }
                END{ printf "%d %d %d %d", x+0, y+0, x+y+0, x+y+a+0 }'
        }
        read -r DX DY DS DT <<< "$(counts "${DEID}")"
        read -r BX BY BS BT <<< "$(counts "${BGID}")"
        [[ "${DT}" -gt 0 && "${BT}" -gt 0 ]] || { echo "[SKIP] ${REF} min${ML}: no mapped ids"; continue; }

        echo "[${REF} min${ML}] DE ${DT} (X=${DX} Y=${DY} sex=${DS}) | tested ${BT} (X=${BX} Y=${BY} sex=${BS})"

        for CLASS in X Y SEX; do
            case "${CLASS}" in
                X)   DC=${DX}; BC=${BX} ;;
                Y)   DC=${DY}; BC=${BY} ;;
                SEX) DC=${DS}; BC=${BS} ;;
            esac
            DE_ON=${DC}; DE_OFF=$(( DT - DC ))
            NOT_DE_ON=$(( BC - DC )); NOT_DE_OFF=$(( (BT - BC) - (DT - DC) ))
            if [[ ${NOT_DE_ON} -lt 0 || ${NOT_DE_OFF} -lt 0 ]]; then
                echo "  [WARN] ${CLASS}: DE set is not a subset of tested set - skipping"
                continue
            fi
            PD=$(awk -v a=${DC} -v b=${DT} 'BEGIN{printf "%.2f",(b>0?100*a/b:0)}')
            PB=$(awk -v a=${BC} -v b=${BT} 'BEGIN{printf "%.2f",(b>0?100*a/b:0)}')
            echo -e "${REF}\t${ML}\t${CLASS}\t${DE_ON}\t${DE_OFF}\t${NOT_DE_ON}\t${NOT_DE_OFF}\t${DC}\t${DT}\t${BC}\t${BT}\t${PD}\t${PB}" >> "${TSV}"
        done
    done
done

echo
echo "Counts written: ${TSV}"
echo "Next: Rscript sexlinked_mrna_fisher.R"
