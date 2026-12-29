#!/bin/bash
# rexec.sh SRC_RUN_DIR TAG : re-run the R scripts saved by one App run, unmodified and in their original order, outside the App.
# A new empty folder is bind-mounted at the original output path, so no path in any script has to change.
set -u
SRC=$1; TAG=$2; T=/Users/USER/MCP_apps/goose_rerun; RUN=$(basename "$SRC"); ORIG=$(sed -n 's/^output_dir <- "\(.*\)"/\1/p' "$SRC/scripts/setup_metacells.R"); N=$T/workspace_rexec/$TAG
[ -e "$N" ] && { echo "exists: $N"; exit 1; }; mkdir -p "$N"/{scripts,results,plots,tables,state,enrichr_plots,TOM}; cp -p "$SRC"/scripts/*.R "$N/scripts/"
(cd "$SRC/results" && stat -f '%m %N' *_result.json | sort -n | awk '{print $2}' | sed 's/_result.json//') > "$N/order.txt"
DS=$T/workspace/GSE208081_MHb_neuronmap.rds
docker run --rm --init --platform linux/arm64 --name "rexec-$TAG" --mount "type=bind,src=$N,dst=$ORIG" --mount "type=bind,src=$DS,dst=$DS,readonly" --workdir "$ORIG" --entrypoint /bin/bash sinnn90/hdwgcna-mcp-app:1.0.0 -c '
for s in $(cat order.txt); do f=scripts/$s.R; [ -f $f ] || { echo "MISSING $s"; continue; }; t=$(date +%s)
 [ $s = enrichment_analysis ] && for m in scripts/module_network_*.R; do [ -f $m ] && { Rscript $m > results/rexec_$(basename $m).log 2>&1; echo "$(basename $m) exit $? $(( $(date +%s)-t ))s"; }; done; t=$(date +%s)
 Rscript $f > results/rexec_$s.log 2>&1; echo "$s exit $? $(( $(date +%s)-t ))s"; done' | tee "$N/rexec_summary.txt"
