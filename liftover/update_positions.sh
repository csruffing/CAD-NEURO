#!/usr/bin/env bash
# Replace positions in a sumstats file with lifted-over positions.
# SNPs that failed liftover are dropped.
# Usage: update_positions.sh lifted.bed sumstats.tsv POS_COL SNP_COL > out.tsv
set -euo pipefail
awk -v pc="$3" -v sc="$4" 'BEGIN{FS=OFS="\t"}
  NR==FNR {pos[$4]=$3; next}
  FNR==1 {print; next}
  ($sc in pos) {$pc=pos[$sc]; print}' "$1" "$2"
