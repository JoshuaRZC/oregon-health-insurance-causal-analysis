.PHONY: all prepare benchmark observational diagnostics sensitivity iv principal-strata partial-identification pilot sensitivity-pilot test

all: partial-identification

prepare:
	Rscript scripts/01_data-preparation.R

benchmark: prepare
	Rscript scripts/02_published-benchmark.R

observational: benchmark
	Rscript scripts/03_observational-analysis.R

diagnostics: observational
	Rscript scripts/04_balance-diagnostics.R

sensitivity: diagnostics
	Rscript scripts/05_sensitivity-analysis.R

iv: sensitivity
	Rscript scripts/06_instrumental-variables.R

principal-strata: iv
	Rscript scripts/07_principal-stratification.R

partial-identification: principal-strata
	Rscript scripts/08_partial-identification.R

sensitivity-pilot: observational
	Rscript scripts/05_sensitivity-pilot.R

pilot: observational
	Rscript scripts/04_bootstrap-pilot.R

test:
	@set -e; for test in tests/test-*.R; do \
		Rscript "$$test"; \
	done
