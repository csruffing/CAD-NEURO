#!/usr/bin/env bash
# Keep genes passing Bonferroni on p_SMR that also pass HEIDI (p_HEIDI > 0.05).
# Usage: bonferroni_hits.sh results.smr > hits.smr
set -euo pipefail
n=$(awk 'NR>1{print $3}' "$1" | sort -u | wc -l)
awk -F'\t' -v t="$(echo "0.05/$n" | bc -l)" 'NR==1 || ($19<t && $20>0.05)' "$1"
