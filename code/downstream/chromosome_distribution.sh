#!/usr/bin/env bash
# chromosome_distribution.sh - X, Y and autosome counts of DE lncRNAs (Y_vs_X) for each reference, arm and
# length threshold. Run from PROJECT_DIR.

set -uo pipefail

TAB=$(printf '\t')

col_idx () { head -1 "$1" | awk -F'\t' -v w="$2" '{for(i=1;i<=NF;i++) if($i==w){print i;exit}}'; }

RES="${PROJECT_DIR:?}/results"
OUT="qc_report"
mkdir -p "${OUT}"

die(){ echo "[ERROR] $*" >&2; exit 1; }

BRAHMANY_X="NC_040105.1"
BRAHMANY_Y="CM011803.1"
ARSUCD2_X="NC_037357.1"
ARSUCD2_Y="NC_082638.1"

echo "=================================================================="
echo " Sex-chromosome accessions in use (confirmed against reference files)"
echo "=================================================================="
echo "  brahmanY X : ${BRAHMANY_X}"
echo "  brahmanY Y : ${BRAHMANY_Y}"
echo "  ARSUCD2  X : ${ARSUCD2_X}"
echo "  ARSUCD2  Y : ${ARSUCD2_Y}"
echo "=================================================================="
echo

build_chr_lookup() {
    local gtf="$1" out_tsv="$2"
    awk -F'\t' '
        match($9, /transcript_id "[^"]+"/) {
            t = substr($9, RSTART+15, RLENGTH-16)
            print t "\t" $1
        }
    ' "${gtf}" | sort -u -k1,1 > "${out_tsv}"
}

REPORT="${OUT}/chromosome_distribution.md"
{
echo "# Chromosome distribution of DE lncRNAs (Y_vs_X, padj<0.05)"
echo
echo "Built from existing DE result tables and consensus GTFs - no new"
echo "differential expression or assembly was run."
echo
} > "${REPORT}"

for REF in brahmanY ARSUCD2; do
    XACC="${ARSUCD2_X}"; YACC="${ARSUCD2_Y}"
    [[ "${REF}" == "brahmanY" ]] && { XACC="${BRAHMANY_X}"; YACC="${BRAHMANY_Y}"; }

    for ARM in multi mono; do
        for ML in 200 100; do
            if [[ "${ARM}" == "multi" ]]; then
                DE_TSV="${RES}/07_DE/${REF}/lncRNA/minlen${ML}/results/Y_vs_X.tsv"
                CONS_GTF="${RES}/06_codpot/${REF}/minlen${ML}/consensus/lncRNA_consensus.gtf"
            else
                DE_TSV="${RES}/mono_arm/${REF}/07_DE/lncRNA/minlen${ML}/results/Y_vs_X.tsv"
                CONS_GTF="${RES}/06_codpot_mono/${REF}/minlen${ML}/final/minlen${ML}/consensus/lncRNA_consensus.gtf"
            fi

            [[ -s "${DE_TSV}" ]]   || { echo "[SKIP] missing: ${DE_TSV}"; continue; }
            [[ -s "${CONS_GTF}" ]] || { echo "[SKIP] missing: ${CONS_GTF}"; continue; }

            LOOKUP="${OUT}/.lookup_${REF}_${ARM}_${ML}.tsv"
            build_chr_lookup "${CONS_GTF}" "${LOOKUP}"

            DE_IDS="${OUT}/.de_ids_${REF}_${ARM}_${ML}.txt"
            IDC=$(col_idx "${DE_TSV}" "transcript_id"); PADJC=$(col_idx "${DE_TSV}" "padj")
            if [[ -z "${IDC}" || -z "${PADJC}" ]]; then
                echo "[ERROR] ${DE_TSV}: header lacks transcript_id/padj -- skipping"; continue
            fi
            awk -F'\t' -v ic="${IDC}" -v pc="${PADJC}" 'NR>1 && $pc!="NA" && $pc!="" && $pc+0<0.05 {print $ic}' "${DE_TSV}" > "${DE_IDS}"
            N_DE=$(wc -l < "${DE_IDS}" | tr -d ' ')

            RESULT=$(join -t "${TAB}" -1 1 -2 1 \
                <(sort -k1,1 "${DE_IDS}") "${LOOKUP}" 2>/dev/null \
                | awk -F'\t' -v X="${XACC}" -v Y="${YACC}" '
                    { if (Y!="" && $2==Y) y++; else if (X!="" && $2==X) x++; else auto++ }
                    END { printf "%d\t%d\t%d", x+0, y+0, auto+0 }
                ')
            N_X=$(echo "${RESULT}" | cut -f1)
            N_Y=$(echo "${RESULT}" | cut -f2)
            N_AUTO=$(echo "${RESULT}" | cut -f3)
            N_MATCHED=$((N_X + N_Y + N_AUTO))

            {
                echo "## ${REF} - ${ARM}-exonic - minlen${ML}"
                echo
                echo "| DE lncRNAs (padj<0.05) | matched to a chromosome | X | Y | autosome |"
                echo "|---|---|---|---|---|"
                echo "| ${N_DE} | ${N_MATCHED} | ${N_X} | ${N_Y} | ${N_AUTO} |"
                if [[ "${N_MATCHED}" -ne "${N_DE}" ]]; then
                    echo
                    echo "_[WARN] ${N_DE} DE ids but only ${N_MATCHED} matched a chromosome via the_"
                    echo "_consensus GTF lookup - $((N_DE - N_MATCHED)) unmatched. Possible ID-format_"
                    echo "_mismatch between the DE table and this GTF; verify before trusting this row._"
                fi
                echo
            } >> "${REPORT}"

            echo "[${REF}/${ARM}/min${ML}] DE=${N_DE} matched=${N_MATCHED}  X=${N_X} Y=${N_Y} auto=${N_AUTO}"
        done
    done
done

echo
echo "Report: ${REPORT}"
echo "Intermediate lookup/id files kept at qc_report/.lookup_* and .de_ids_*"
echo "for your own inspection or re-use - safe to delete afterward."
