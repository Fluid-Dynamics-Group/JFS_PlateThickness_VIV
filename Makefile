# Entry points.  `make help` lists them; see README.md for what each needs.
.PHONY: help data figures test test-fast smoke
help:
	@echo "make data       fetch the figure input data from Zenodo (./download_data.sh)"
	@echo "make figures    rebuild all figures into figures/rebuilt and compare with figures/"
	@echo "make test-fast  generators + plate frequency + figures (no CFD)"
	@echo "make smoke      short runs of the rigid, FSI and stabilityFoam cases"
	@echo "make test       everything (tests/run_all.sh)"
data:
	./download_data.sh
figures:
	./reproduce_figures.sh
test:
	tests/run_all.sh
test-fast:
	python3 tests/test_generators.py
	python3 tests/test_plate_frequency.py
	tests/test_figures.sh
smoke:
	SKIP_FAST=1 tests/run_all.sh
