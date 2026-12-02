#!/usr/bin/env bash
# Convert GWAS sumstats into SMR's .ma format (SNP A1 A2 freq b se p n).
# Usage: to_ma.sh gwas.tsv SNP A1 A2 BETA SE P > trait.ma   (column numbers)
set -euo pipefail
awk -v s="$2" -v a1="$3" -v a2="$4" -v b="$5" -v se="$6" -v p="$7" 'BEGIN{FS=OFS="\t"
  print "SNP","A1","A2","freq","b","se","p","n"}
  NR>1 && $s!="NA" {print $s,$a1,$a2,"NA",$b,$se,$p,"NA"}' "$1"
