LATEXMK ?= latexmk
LATEX_FLAGS = -pdf -halt-on-error -interaction=nonstopmode -file-line-error
PYTHON ?= python3
export OPENBLAS_NUM_THREADS = 1
export OMP_NUM_THREADS = 1

.PHONY: all planar weak three guide check check-planar check-three
all: planar weak three guide

planar:
	mkdir -p .build/planar docs
	cd 2d/planar && $(LATEXMK) $(LATEX_FLAGS) -outdir=../../.build/planar main.tex
	cp .build/planar/main.pdf docs/planar-higgs.pdf

weak:
	mkdir -p .build/weak docs
	cd 2d/weak-coupling && $(LATEXMK) $(LATEX_FLAGS) -outdir=../../.build/weak weak-higgs.tex
	cp .build/weak/weak-higgs.pdf docs/weak-higgs.pdf

three:
	mkdir -p .build/three docs
	cd 3d && $(LATEXMK) $(LATEX_FLAGS) -outdir=../.build/three main.tex
	cp .build/three/main.pdf docs/three-dimensional-higgs.pdf

guide:
	mkdir -p .build/guide docs
	cd guide && $(LATEXMK) $(LATEX_FLAGS) -outdir=../.build/guide main.tex
	cp .build/guide/main.pdf docs/proof-guide.pdf

check: check-planar check-three

check-planar:
	$(PYTHON) -B 2d/planar/checks.py

check-three:
	$(PYTHON) -B 3d/checks/run.py
