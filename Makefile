.PHONY: all prepare test

all: prepare

prepare:
	Rscript scripts/01_data-preparation.R

test:
	@set -e; for test in tests/test-*.R; do \
		Rscript "$$test"; \
	done
