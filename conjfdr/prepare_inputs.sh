#!/usr/bin/env bash
# Convert sumstats into the .mat format pleiofdr needs.
# Usage: prepare_inputs.sh sumstats.tsv N PLEIOFDR_DIR REF_FILE out_prefix
set -euo pipefail
conv="$3/python_convert/sumstats.py"
python "$conv" csv --sumstats "$1" --chr CHR --bp BP --snp SNP --a1 A1 --a2 A2 \
  --beta BETA --se SE --pval P --n-val "$2" --out "$5.csv" --force --sep $'\t'
python "$conv" zscore --sumstats "$5.csv" --effect BETA --out "$5_z.csv"
python "$conv" mat --sumstats "$5.csv" --ref "$4" --out "$5.mat"
