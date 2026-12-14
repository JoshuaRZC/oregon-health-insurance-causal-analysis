.PHONY: all prepare benchmark observational test

all: observational

prepare:
	Rscript scripts/01_data-preparation.R

benchmark: prepare
	Rscript scripts/02_published-benchmark.R

observational: benchmark
	Rscript scripts/03_observational-analysis.R

test:
	@set -e; for test in tests/test-*.R; do \
		Rscript "$$test"; \
	done
