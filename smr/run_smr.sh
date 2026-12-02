#!/usr/bin/env bash
# Usage: run_smr.sh trait.ma eqtl_besd_prefix out_prefix
set -euo pipefail
source "$(dirname "$0")/../config.sh"
"$SMR_BIN" --bfile "$LD_REF_BFILE" --gwas-summary "$1" \
  --beqtl-summary "$2" --out "$3" --thread-num 10
