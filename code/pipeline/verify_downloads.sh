#!/usr/bin/env bash
# verify_downloads.sh - checks the downloaded reference files (zip integrity, genome and annotation present,
# sequence names, X and Y present). Changes nothing.

set -uo pipefail

H_REF="${PROJECT_DIR:?}/reference"
DL="${H_REF}/downloads"

ok(){   printf "  \033[32m[OK]\033[0m    %s\n" "$1"; }
bad(){  printf "  \033[31m[BAD]\033[0m   %s\n" "$1"; }
warn(){ printf "  \033[33m[WARN]\033[0m  %s\n" "$1"; }
info(){ printf "  [INFO]  %s\n" "$1"; }
hr(){ printf '%s\n' "------------------------------------------------------------------"; }

check_zip(){
    local z="$1"
    if [[ ! -f "$z" ]]; then bad "zip missing: $z"; return 1; fi
    local size; size=$(du -h "$z" | cut -f1)
    if unzip -tq "$z" >/dev/null 2>&1; then ok "zip intact ($size): $(basename "$z")"; return 0
    else bad "zip TRUNCATED/corrupt ($size): $z - needs re-download"; return 1; fi
}

inspect_assembly(){
    local label="$1" root="$2"
    hr; echo "### ${label}   (${root})"; hr
    [[ -d "$root" ]] || { bad "download dir absent: $root"; return; }

    [[ -f "${root}/.download_ok" ]] && ok ".download_ok present (script will skip re-download)" \
                                    || warn ".download_ok absent (script will re-download this)"

    local data="${root}/ncbi_dataset/data"
    [[ -d "$data" ]] || { bad "no ncbi_dataset/data - extract incomplete"; return; }

    local fna gff gtf
    fna=$(find "$data" -maxdepth 2 -name '*_genomic.fna' 2>/dev/null | head -1)
    gff=$(find "$data" -maxdepth 2 -iname '*.gff*' 2>/dev/null | head -1)
    gtf=$(find "$data" -maxdepth 2 -iname '*.gtf' 2>/dev/null | head -1)

    if [[ -n "$fna" && -s "$fna" ]]; then
        ok "genome FASTA: $(basename "$fna")  ($(du -h "$fna"|cut -f1))"
    else
        bad "genome FASTA missing"; return
    fi

    if [[ -n "$gff" && -s "$gff" ]]; then
        local ntx; ntx=$(grep -c $'\ttranscript\t' "$gff" 2>/dev/null || echo "?")
        ok "annotation GFF: $(basename "$gff")  ($(du -h "$gff"|cut -f1), ~${ntx} transcript lines)"
    elif [[ -n "$gtf" && -s "$gtf" ]]; then
        ok "annotation GTF: $(basename "$gtf")  ($(du -h "$gtf"|cut -f1))"
    else
        bad "NO annotation (GFF/GTF) in this download (GenBank GCA assemblies are often unannotated)"
    fi

    local nseq firsthdrs
    nseq=$(grep -c '^>' "$fna")
    info "sequences in FASTA: ${nseq}"
    echo "         first headers:"
    grep '^>' "$fna" | head -3 | sed 's/^/           /'

    local first_id; first_id=$(grep -m1 '^>' "$fna" | sed 's/^>//' | awk '{print $1}')
    case "$first_id" in
        NC_*|NW_*|NT_*) info "naming: RefSeq style (NC_/NW_) - '${first_id}'";;
        CM*|JA*|QUOT*)  info "naming: GenBank style (CM/JA…) - '${first_id}'";;
        *)              info "naming: '${first_id}' (unclassified)";;
    esac

    local xh yh
    xh=$(grep -i -m1 "chromosome X" "$fna" || true)
    yh=$(grep -i -m1 "chromosome Y" "$fna" || true)
    [[ -n "$xh" ]] && ok  "X present: $(echo "$xh"|sed 's/^>//;s/,.*//')" || info "no 'chromosome X' header text"
    [[ -n "$yh" ]] && ok  "Y present: $(echo "$yh"|sed 's/^>//;s/,.*//')" || info "no 'chromosome Y' header text"
}

echo "=================================================================="
echo " REFERENCE DOWNLOAD VERIFICATION (read-only)   $(date)"
echo "=================================================================="

hr; echo "### Zip integrity"; hr
for z in "${DL}/brahman/"*.zip "${DL}/angus/"*.zip "${DL}/arsucd2/"*.zip; do
    [[ -e "$z" ]] && check_zip "$z"
done

inspect_assembly "BRAHMAN (want annotated RefSeq GCF)" "${DL}/brahman"
inspect_assembly "ANGUS (Y donor; annotation not required)" "${DL}/angus"
inspect_assembly "ARS-UCD2.0 (taurine, want X+Y)" "${DL}/arsucd2"

hr; echo "### Existing grafted build (brahmanY/)"; hr
GEN="${H_REF}/brahmanY/genome.fa"
if [[ -f "$GEN" ]]; then
    warn "genome.fa already exists ($(du -h "$GEN"|cut -f1)) - from the OLD (GCA) attempt if not yet reset"
    info "its sequence naming:"
    grep -m1 '^>' "$GEN" | sed 's/^/           /'
    Y_REC="${H_REF}/angus_Y_seqname.txt"
    [[ -f "$Y_REC" ]] && info "recorded Y name: $(cat "$Y_REC")"
    if [[ -f "${GEN}.fai" ]]; then
        info "grafted .fai present; checking Y line:"
        grep -i "$(cat "$Y_REC" 2>/dev/null || echo CM011803.1)" "${GEN}.fai" | sed 's/^/           /' || warn "Y name not in .fai"
    fi
else
    info "no grafted genome.fa yet (clean slate for brahmanY)"
fi

echo
echo "=================================================================="
echo " Summary:"
echo "  * BRAHMAN must show an annotation line. If it says 'NO annotation',"
echo "    that download is the GCA copy and must be replaced with GCF."
echo "  * If BRAHMAN naming is GenBank (CM…) but you switch to GCF for the"
echo "    annotation, the grafted genome.fa must be REBUILT from the GCF FASTA"
echo "    (don't mix GCA genome + GCF annotation)."
echo "  * ANGUS only needs a valid FASTA with a Y - annotation not required."
echo "  * ARS-UCD2.0 should show BOTH X and Y present."
echo "=================================================================="
