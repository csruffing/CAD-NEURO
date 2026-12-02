#!/usr/bin/env bash
# Partitioned heritability for each brain development stage annotation.
# Usage: h2_by_stage.sh trait.sumstats.gz ANNOT_ROOT out_dir
set -euo pipefail
source "$(dirname "$0")/../config.sh"
mkdir -p "$3"
for stage in Adult Late_Postnatal Early_Postnatal Prenatal; do
  python "$LDSC_DIR/ldsc.py" --h2 "$1" \
    --ref-ld-chr "$2/$stage/hg19_combined/${stage}_chr,$BASELINE" \
    --w-ld-chr "$WEIGHTS" --frqfile-chr "$FRQ" --overlap-annot \
    --print-snps "$HM3_SNPS" --print-coefficients --out "$3/$stage"
done
