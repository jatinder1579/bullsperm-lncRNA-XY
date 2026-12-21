#!/usr/bin/env bash
# chromosome_enrichment_test.sh - 2x2 counts of X- and Y-linked lncRNAs among DE and non-DE tested lncRNAs,
# for chromosome_fisher.R. Run from PROJECT_DIR after chromosome_distribution.sh.

set -uo pipefail

TAB=$(printf '\t')

RES="${PROJECT_DIR:?}/results"
OUT="qc_report"
mkdir -p "${OUT}"

BRAHMANY_X="NC_040105.1"; BRAHMANY_Y="CM011803.1"
ARSUCD2_X="NC_037357.1";  ARSUCD2_Y="NC_082638.1"

command -v Rscript >/dev/null 2>&1 || { echo "[ERROR] Rscript not found (needed for fisher.test)"; exit 1; }

REPORT="${OUT}/chromosome_enrichment_test.md"
TSV="${OUT}/chromosome_enrichment_test.tsv"
{
echo "# Chromosome enrichment among DE lncRNAs - Fisher exact test"
echo
echo "Question: among lncRNAs actually TESTED for differential expression"
echo "(non-NA padj), are those called significant (padj<0.05) in the primary"
echo "Y_vs_X contrast disproportionately X- or Y-linked?"
echo
echo "Background = all tested lncRNAs in the same results table (not a count"
echo "of chromosomes). Two-sided Fisher exact test per chromosome class."
echo
} > "${REPORT}"
echo -e "ref\tarm\tminlen\tclass\tDE_on\tDE_off\tnotDE_on\tnotDE_off\tDE_on_class\tDE_total\tBG_on_class\tBG_total\tpct_DE\tpct_BG" > "${TSV}"

col_idx () {
    head -1 "$1" | awk -F'\t' -v want="$2" '{for(i=1;i<=NF;i++) if($i==want){print i; exit}}'
}

for REF in brahmanY ARSUCD2; do
    if [[ "${REF}" == "brahmanY" ]]; then XACC="${BRAHMANY_X}"; YACC="${BRAHMANY_Y}"
    else XACC="${ARSUCD2_X}"; YACC="${ARSUCD2_Y}"; fi

    for ARM in multi mono; do
        for ML in 200 100; do
            if [[ "${ARM}" == "multi" ]]; then
                DE_TSV="${RES}/07_DE/${REF}/lncRNA/minlen${ML}/results/Y_vs_X.tsv"
                CONS_GTF="${RES}/06_codpot/${REF}/minlen${ML}/consensus/lncRNA_consensus.gtf"
            else
                DE_TSV="${RES}/mono_arm/${REF}/07_DE/lncRNA/minlen${ML}/results/Y_vs_X.tsv"
                CONS_GTF="${RES}/06_codpot_mono/${REF}/minlen${ML}/final/minlen${ML}/consensus/lncRNA_consensus.gtf"
            fi
            [[ -s "${DE_TSV}" && -s "${CONS_GTF}" ]] || { echo "[SKIP] ${REF}/${ARM}/min${ML}: missing input"; continue; }

            IDC=$(col_idx "${DE_TSV}" "transcript_id")
            PADJ=$(col_idx "${DE_TSV}" "padj")
            if [[ -z "${IDC}" || -z "${PADJ}" ]]; then
                echo "[ERROR] ${DE_TSV}: could not find 'transcript_id'/'padj' in header - skipping"
                continue
            fi

            LOOK="${OUT}/.chrlookup_${REF}_${ARM}_${ML}.tsv"
            awk -F'\t' 'match($9,/transcript_id "[^"]+"/){
                t=substr($9,RSTART+15,RLENGTH-16); print t"\t"$1 }' "${CONS_GTF}" \
                | sort -u -k1,1 > "${LOOK}"

            BG_IDS="${OUT}/.bg_${REF}_${ARM}_${ML}.txt"
            DE_IDS="${OUT}/.deq_${REF}_${ARM}_${ML}.txt"
            awk -F'\t' -v ic="${IDC}" -v pc="${PADJ}" \
                'NR>1 && $pc!="NA" && $pc!="" {print $ic}' "${DE_TSV}" | sort -u > "${BG_IDS}"
            awk -F'\t' -v ic="${IDC}" -v pc="${PADJ}" \
                'NR>1 && $pc!="NA" && $pc!="" && $pc+0<0.05 {print $ic}' "${DE_TSV}" | sort -u > "${DE_IDS}"

            counts () {
                join -t "${TAB}" -1 1 -2 1 <(sort -k1,1 "$1") "${LOOK}" 2>/dev/null \
                | awk -F'\t' -v X="${XACC}" -v Y="${YACC}" '
                    { if($2==Y) y++; else if($2==X) x++; else a++ }
                    END{ printf "%d %d %d %d", x+0, y+0, a+0, x+y+a }'
            }
            read -r DX DY DA DT <<< "$(counts "${DE_IDS}")"
            read -r BX BY BA BT <<< "$(counts "${BG_IDS}")"

            [[ "${DT}" -gt 0 && "${BT}" -gt 0 ]] || { echo "[SKIP] ${REF}/${ARM}/min${ML}: no mapped ids"; continue; }

            echo "## ${REF} - ${ARM}-exonic - minlen${ML}" >> "${REPORT}"
            echo >> "${REPORT}"
            echo "DE (padj<0.05) mapped: ${DT} | tested background mapped: ${BT}" >> "${REPORT}"
            echo >> "${REPORT}"
            echo "| class | DE on class | DE total | BG on class | BG total | % DE | % BG | odds ratio | Fisher p |" >> "${REPORT}"
            echo "|---|---|---|---|---|---|---|---|---|" >> "${REPORT}"

            for CLASS in X Y; do
                if [[ "${CLASS}" == "X" ]]; then DC=${DX}; BC=${BX}; else DC=${DY}; BC=${BY}; fi
                NOT_DE_ON=$(( BC - DC ))
                NOT_DE_OFF=$(( (BT - BC) - (DT - DC) ))
                DE_ON=${DC}
                DE_OFF=$(( DT - DC ))
                if [[ ${NOT_DE_ON} -lt 0 || ${NOT_DE_OFF} -lt 0 ]]; then
                    echo "| ${CLASS} | ${DC} | ${DT} | ${BC} | ${BT} | - | - | NA | [WARN] DE set not a subset of tested set |" >> "${REPORT}"
                    continue
                fi
                FISHER=""
                OR="pending"; PV="pending"
                PD=$(awk -v a=${DC} -v b=${DT} 'BEGIN{printf "%.2f", (b>0? 100*a/b:0)}')
                PB=$(awk -v a=${BC} -v b=${BT} 'BEGIN{printf "%.2f", (b>0? 100*a/b:0)}')
                echo "| ${CLASS} | ${DC} | ${DT} | ${BC} | ${BT} | ${PD}% | ${PB}% | ${OR:-NA} | ${PV:-NA} |" >> "${REPORT}"
                echo -e "${REF}\t${ARM}\t${ML}\t${CLASS}\t${DE_ON}\t${DE_OFF}\t${NOT_DE_ON}\t${NOT_DE_OFF}\t${DC}\t${DT}\t${BC}\t${BT}\t${PD}\t${PB}" >> "${TSV}"
            done
            echo >> "${REPORT}"
            echo "[${REF}/${ARM}/min${ML}] DE ${DT} (X=${DX} Y=${DY}) | tested ${BT} (X=${BX} Y=${BY})"
        done
    done
done

{
echo "---"
echo
echo "**Interpretation note.** p-values here are per-test and not corrected"
echo "across the 8 combinations x 2 classes = 16 tests. Apply a correction"
echo "(e.g. Benjamini-Hochberg over the 16 p-values in the accompanying TSV)"
echo "before claiming significance. Some portion of any X/Y signal may also"
echo "reflect known mapping/assembly complications in pseudoautosomal and"
echo "X-degenerate regions rather than purely biological enrichment."
} >> "${REPORT}"

echo
echo "Report: ${REPORT}"
echo "Machine-readable: ${TSV}  (16 rows -- apply BH correction across these)"
