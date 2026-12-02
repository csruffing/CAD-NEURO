#!/usr/bin/env bash
# Keep chosen columns and drop rows with NA in any of them.
# Usage: select_columns.sh in.tsv "4,5,8,10,1" > out.tsv
set -euo pipefail
awk -v cols="$2" 'BEGIN{FS=OFS="\t"; n=split(cols,c,",")}
  {for(i=1;i<=n;i++) if($c[i]=="NA") next
   line=$c[1]; for(i=2;i<=n;i++) line=line OFS $c[i]; print line}' "$1"
