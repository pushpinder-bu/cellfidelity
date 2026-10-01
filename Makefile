PY ?= python3

.PHONY: help test sim clean-pyc

help:
	@echo "make test   - run the full test suite on synthetic data (CPU, <60s)"
	@echo "make sim    - run the V1 kill-switch demo on synthetic ground truth"

test:
	$(PY) -m pytest -q

sim:
	$(PY) -m cellfidelity.demo

clean-pyc:
	find . -name '__pycache__' -type d -prune -exec rm -rf {} +
