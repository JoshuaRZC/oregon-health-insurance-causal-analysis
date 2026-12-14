.PHONY: all prepare benchmark test

all: benchmark

prepare:
	Rscript scripts/01_data-preparation.R

benchmark: prepare
	Rscript scripts/02_published-benchmark.R

test:
	@set -e; for test in tests/test-*.R; do \
		Rscript "$$test"; \
	done
