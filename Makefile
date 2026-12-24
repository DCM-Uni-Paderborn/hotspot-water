PYTHON ?= python3
export MPLBACKEND = Agg
export PYTHONDONTWRITEBYTECODE = 1

.PHONY: all verify

all:
	$(PYTHON) hotspot_analysis.py
	$(PYTHON) water_controls.py
	$(PYTHON) letter_figures.py
	$(PYTHON) letter_panels.py
	$(PYTHON) existing_survival.py
	$(PYTHON) verify.py

verify:
	$(PYTHON) verify.py
