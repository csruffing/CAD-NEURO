#!/usr/bin/env bash
# Find genes that are SMR hits for both traits, with each trait's p-value.
# Usage: shared_genes.sh trait1_hits.smr trait2_hits.smr > shared.tsv
set -euo pipefail
join -t$'\t' <(awk 'NR>1{print $3"\t"$19}' "$1" | sort -k1,1) \
             <(awk 'NR>1{print $3"\t"$19}' "$2" | sort -k1,1)
