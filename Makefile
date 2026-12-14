.PHONY: all prepare benchmark observational diagnostics pilot test

all: diagnostics

prepare:
	Rscript scripts/01_data-preparation.R

benchmark: prepare
	Rscript scripts/02_published-benchmark.R

observational: benchmark
	Rscript scripts/03_observational-analysis.R

diagnostics: observational
	Rscript scripts/03_balance-diagnostics.R
	Rscript scripts/03_socioeconomic-comparison.R

pilot: observational
	Rscript scripts/03_bootstrap-pilot.R

test:
	@set -e; for test in tests/test-*.R; do \
		Rscript "$$test"; \
	done
