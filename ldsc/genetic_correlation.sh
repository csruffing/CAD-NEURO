#!/usr/bin/env bash
# Genetic correlation between two traits.
# Usage: genetic_correlation.sh trait1.sumstats.gz trait2.sumstats.gz out_prefix
set -euo pipefail
source "$(dirname "$0")/../config.sh"
python "$LDSC_DIR/ldsc.py" --rg "$1","$2" \
  --ref-ld-chr "$EUR_LD" --w-ld-chr "$EUR_LD" --out "$3"
