.PHONY: all clean
all:
	mkdir -p build
	latexmk -pdf -interaction=nonstopmode -halt-on-error -outdir=build main.tex
clean:
	rm -rf build
