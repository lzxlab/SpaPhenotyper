#!/usr/bin/env bash
# Invoke from the repository root. Choose a fresh output directory for each run.
set -euo pipefail
if [[ $# -ne 5 ]]; then
  echo 'Usage: bash scripts/run_pipeline.sh SLIDES MPP_CSV WEIGHTS THRESHOLDS_CSV NEW_OUT_DIR' >&2
  exit 2
fi
slides=$1
mpp=$2
weights=$3
cutoffs=$4
out=$5
[[ -d "$slides" && -f "$mpp" && -d "$weights" && -f "$cutoffs" ]] || { echo "Check input paths" >&2; exit 2; }
[[ ! -e "$out" ]] || { echo "Choose a new output path" >&2; exit 2; }
checksum_file="$(pwd)/weights/SHA256SUMS.txt"
(cd "$weights" && sha256sum -c "$checksum_file")
mkdir -p "$out"
cp "$cutoffs" "$out/thresholds.csv"
python -m pip freeze > "$out/python_packages.txt"
Rscript -e 'print(sessionInfo()); print(sapply(c("data.table","deldir","dplyr","tidyr","dbscan","magrittr","purrr","rlang"),packageVersion))' > "$out/R_packages.txt"
python scripts/run_batch.py --input-dir "$slides" --mpp-csv "$mpp" \
  --pannuke-weights "$weights/KongNet_PanNuke_1.pth" \
  --conic-weights "$weights/KongNet_CoNIC_1.pth" \
  --inflammatory-refine-mode lymphoid_positive --lymphoid-radius-um 5 \
  --output-root "$out/inference"
Rscript scripts/compute_he2ct_spatial_metrics.R --input-dir "$out/inference/single_cell" --out-dir "$out/spatial" --thresholds "$out/thresholds.csv"
Rscript scripts/assign_final_spatial_phenotypes.R --input "$out/spatial/he2ct_slide_metrics.csv" \
  --thresholds "$out/thresholds.csv" --out "$out/phenotypes.csv"
