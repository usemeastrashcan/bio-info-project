# Convenience targets; run inside the conda env:  conda activate homology-leakage
# `make all` is the same as `bash run_all.sh`.
PY := python

.PHONY: all clean-run data prepare features identity models metrics hpa tool test env

all:
	bash run_all.sh

clean-run:
	bash run_all.sh --clean

data:
	$(PY) src/00_download_data.py
prepare: data
	$(PY) src/01_prepare_data.py
features: prepare
	$(PY) src/02_features.py --part all
identity: prepare
	$(PY) src/03_mmseqs_identity.py
models: features identity
	$(PY) src/04_splits_and_models.py
metrics: models
	$(PY) src/05_metrics_and_plots.py
hpa: models
	$(PY) src/06_hpa_eval.py
tool: identity
	$(PY) src/07_tool_demo.py
test:
	$(PY) -m pytest -q tests/

env:
	conda env create -f environment.yml
