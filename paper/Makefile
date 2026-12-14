# Run from paper/. The default build needs the archived exhibits and Tectonic.
SHELL := /bin/bash
# Use the draft date (2026-12-13 at noon UTC) for repeatable PDF metadata.
export SOURCE_DATE_EPOCH ?= 1797163200
R := Rscript --vanilla
PYTHON ?= python3
TEX := tectonic
TEXFLAGS ?=
WORKERS ?= 3

.NOTPARALLEL:
.PHONY: all pdf exhibits check check-samplers check-pdf inputs audit empirical simulations posterior reproduce references
.PHONY: monetary monetary-exhibits check-monetary

all: pdf

pdf:
	@mkdir -p cache
	@set -e; for doc in asymmetries title-page slides/asymmetries-slides; do \
		echo "Typesetting $$doc"; \
		log="$$PWD/cache/$${doc##*/}.build"; \
		(cd "$$(dirname "$$doc")" && $(TEX) $(TEXFLAGS) --keep-logs "$$(basename "$$doc").tex") >"$$log" 2>&1 \
			|| { tail -n 40 "$$log"; exit 1; }; \
		if grep -E 'Overfull|Missing character|undefined references|undefined citations|^!' "$$doc.log"; then exit 1; fi; \
	done

check:
	cd data/crc/tables && shasum -a 256 -c ../tables.sha256
	cd .. && $(R) validation/square_crc/reduce.R verify paper/data/crc/tables
	cd .. && $(R) validation/square_crc/check.R
	cd .. && $(R) validation/factor_fair/square/verify.R
	$(R) code/verify.R

# Saved diagnostics only. No package installation or cluster access needed.
check-samplers:
	$(R) us_crc/verify.R us_crc/results
	$(R) us_mixing/verify.R us_mixing/results

# The monetary talk is self-contained. Building never reads the raw CRC draws.
monetary:
	@mkdir -p cache
	@cd slides/monetary && SOURCE_DATE_EPOCH=1797249600 $(TEX) $(TEXFLAGS) --keep-logs monetary.tex \
		> ../../cache/monetary.build 2>&1 || { tail -n 40 ../../cache/monetary.build; exit 1; }
	@if grep -E 'Overfull|Missing character|undefined|multiply defined|^!|out of page boundary' \
		slides/monetary/monetary.log cache/monetary.build; then exit 1; fi

monetary-exhibits:
	$(R) slides/monetary/exhibits.R

check-monetary: monetary
	$(R) slides/monetary/exhibits.R check
	$(PYTHON) code/check_pdf.py --monetary

exhibits: check
	@mkdir -p figures tables cache
	$(R) code/tables.R
	$(R) code/figures.R
	bash code/fonts.sh

check-pdf: pdf
	$(PYTHON) code/check_pdf.py

references:
	bash code/references.sh "$(BST)"

inputs:
	PYTHON="$(PYTHON)" bash code/fetch.sh

audit: inputs check
	$(R) code/check_methods.R
	$(PYTHON) code/audit_estimates.py

empirical: inputs
	@mkdir -p results/distributed
	$(R) code/conditional.R plain
	$(R) code/conditional.R
	$(R) code/timing.R
	$(R) code/event.R
	$(R) code/realtime.R
	$(R) code/joint.R
	$(R) code/accounting.R
	$(R) code/variation.R
	$(R) code/unpooled.R
	$(R) code/check_designs.R
	$(R) code/holdout.R
	$(R) code/measurements.R
	$(R) code/oil.R
	$(R) code/weak_iv.R
	$(R) code/bootstrap.R 9999 8
	$(R) code/bootstrap.R 1999 4
	$(R) code/bootstrap.R 1999 12
	$(R) code/bootstrap.R 1999 16
	$(R) code/sensitivity.R

simulations: inputs
	@mkdir -p results
	$(R) code/experiment.R
	$(R) code/coverage.R
	$(R) code/power.R $(WORKERS)
	$(R) code/wide.R $(WORKERS)

posterior: inputs
	@mkdir -p results
	@set -e; for target in monetary fiscal technology oil; do \
		$(R) code/posterior.R "$$target" 2400000 observed; \
	done

# This never submits cluster jobs. The immutable CRC snapshot is checked locally.
reproduce: empirical simulations posterior audit exhibits check-pdf
