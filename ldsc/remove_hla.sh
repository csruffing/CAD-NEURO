#!/usr/bin/env bash
# Remove the HLA (human leukocyte antigen) region, chr6:25-34 Mb.
# Its complex LD distorts LDSC estimates, especially for immune traits.
# Usage: remove_hla.sh in.tsv out.tsv   (assumes col 1 = CHR, col 2 = BP)
set -euo pipefail
awk 'BEGIN{OFS="\t"} NR==1{print;next} !($1=="6"||$1=="chr6") || $2<25000000 || $2>34000000' "$1" > "$2"
echo "Removed $(( $(wc -l < "$1") - $(wc -l < "$2") )) SNPs"
