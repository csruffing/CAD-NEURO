#!/usr/bin/env bash
# Test many cell types at once (cell-type-specific analysis).
# Usage: h2_cell_types.sh trait.sumstats.gz cell_types.ldcts out_prefix
set -euo pipefail
source "$(dirname "$0")/../config.sh"
python "$LDSC_DIR/ldsc.py" --h2-cts "$1" --ref-ld-chr "$BASELINE" \
  --ref-ld-chr-cts "$2" --w-ld-chr "$WEIGHTS" --frqfile-chr "$FRQ" \
  --print-snps "$HM3_SNPS" --out "$3"
