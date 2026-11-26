#!/usr/bin/env bash
set -euo pipefail
if [ "$#" -ne 9 ]; then
    echo 'Usage: publish_rps_distributions.sh REPO PYTHON INPUT SUMMARY OUTPUT_DIR MPL_CACHE LENGTH_BINS SCORE_BIN_WIDTH EVALUE_CUTOFF' >&2
    exit 2
fi
repo=$1
python=$2
input=$3
summary=$4
output_dir=$5
mpl_cache=$6
length_bins=$7
score_bin_width=$8
evalue_cutoff=$9
"$python" "$repo/scripts/deepclust/search/plot_rps_distributions.py" --input "$input" --summary "$summary" --output-dir "$output_dir" --output-name rps_alignment_distributions_pilot.png --overwrite --matplotlib-cache "$mpl_cache" --length-bins "$length_bins" --score-bin-width "$score_bin_width" --plot-evalue-cutoff "$evalue_cutoff"
figure="$output_dir/rps_alignment_distributions_pilot.png"
cd "$repo"
git add -- "$figure"
git -c user.email=tolstoy@nih.gov commit --only -m 'Add XPB and XPF representative hit distributions' -- "$figure"
git push
