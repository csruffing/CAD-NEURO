#!/usr/bin/env bash
# Make a BED file (chr, start, end, SNP) from a GWAS table for liftover.
# Usage: to_bed.sh sumstats.tsv CHR_COL POS_COL SNP_COL > gwas.bed
set -euo pipefail
awk -v c="$2" -v p="$3" -v s="$4" 'BEGIN{OFS="\t"} NR>1 {print "chr"$c, $p-1, $p, $s}' "$1"
