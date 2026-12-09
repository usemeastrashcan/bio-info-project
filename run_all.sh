#!/usr/bin/env bash
# Run the whole pipeline, in order, from raw data to report figures and tests.
#   bash run_all.sh          # resumes: finished work is skipped
#   bash run_all.sh --clean  # deletes data/processed, results, figures, tmp first (full re-run)
# Each step writes its console output to logs/<step>.log as well.
set -euo pipefail
cd "$(dirname "$0")"

# ---- activate the conda environment (works with Miniforge, Miniconda or an active env)
ENV_NAME=homology-leakage
if [[ "${CONDA_DEFAULT_ENV:-}" != "$ENV_NAME" ]]; then
  for base in "$(conda info --base 2>/dev/null || true)" "$HOME/miniforge3" "$HOME/miniconda3" "$HOME/mambaforge"; do
    if [[ -n "$base" && -f "$base/etc/profile.d/conda.sh" ]]; then
      # shellcheck disable=SC1091
      source "$base/etc/profile.d/conda.sh"; break
    fi
  done
  conda activate "$ENV_NAME"
fi

if [[ "${1:-}" == "--clean" ]]; then
  echo ">> Clean run: removing data/processed results figures tmp (raw data is kept)"
  rm -rf data/processed results figures tmp
  rm -f logs/mmseqs_commands.log   # this log is appended to, so start it fresh
fi

mkdir -p logs
export PYTHONUNBUFFERED=1   # show progress in the logs immediately

step () {  # step <log-name> <command...>
  local name=$1; shift
  echo; echo "================ $name ================"
  local t0=$SECONDS
  "$@" 2>&1 | tee "logs/$name.log"
  echo ">> $name finished in $(( (SECONDS - t0) / 60 )) min $(( (SECONDS - t0) % 60 )) s"
}

step 00_download_data      python src/00_download_data.py
step 01_prepare_data       python src/01_prepare_data.py
step 02_features           python src/02_features.py --part all
step 03_mmseqs_identity    python src/03_mmseqs_identity.py
step 04_splits_and_models  python src/04_splits_and_models.py
step 05_metrics_and_plots  python src/05_metrics_and_plots.py
step 06_hpa_eval           python src/06_hpa_eval.py
step 07_tool_demo          python src/07_tool_demo.py
step tests                 python -m pytest -q tests/
echo; echo "All steps finished. Main tables in results/, figures in figures/."
