#!/usr/bin/env bash
# Convert sumstats to LDSC format.
# Usage: munge.sh in.tsv N SNP_COL A1_COL A2_COL BETA_COL P_COL out_prefix
# Note: in LDSC, A1 is the effect allele.
set -euo pipefail
source "$(dirname "$0")/../config.sh"
python "$LDSC_DIR/munge_sumstats.py" --sumstats "$1" --N "$2" \
  --snp "$3" --a1 "$4" --a2 "$5" --signed-sumstats "$6",0 --p "$7" \
  --merge-alleles "$HM3_MERGE" --chunksize 500000 --out "$8"
