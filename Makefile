LATEXMK ?= latexmk
LATEX_FLAGS = -pdf -halt-on-error -interaction=nonstopmode -file-line-error
PYTHON ?= python3
export OPENBLAS_NUM_THREADS = 1
export OMP_NUM_THREADS = 1

.PHONY: all papers planar large-n weak three core progress guide check check-papers check-planar check-large-n check-three
all: papers weak guide
papers: planar large-n three
three: core progress

planar:
	mkdir -p .build/planar docs
	cd 2d/planar && $(LATEXMK) $(LATEX_FLAGS) -outdir=../../.build/planar main.tex
	cp .build/planar/main.pdf docs/planar-higgs.pdf

large-n:
	mkdir -p .build/large-n docs
	cd 2d/large-n && $(LATEXMK) $(LATEX_FLAGS) -outdir=../../.build/large-n main.tex
	cp .build/large-n/main.pdf docs/planar-large-n.pdf

weak:
	mkdir -p .build/weak docs
	cd 2d/weak-coupling && $(LATEXMK) $(LATEX_FLAGS) -outdir=../../.build/weak weak-higgs.tex
	cp .build/weak/weak-higgs.pdf docs/weak-higgs.pdf

core:
	mkdir -p .build/three docs
	cd 3d && $(LATEXMK) $(LATEX_FLAGS) -outdir=../.build/three main.tex
	cp .build/three/main.pdf docs/three-dimensional-higgs.pdf

progress: core
	$(PYTHON) 3d/paper_refs.py .build/three
	cd 3d && $(LATEXMK) $(LATEX_FLAGS) -outdir=../.build/three progress.tex
	cp .build/three/progress.pdf docs/higher-rank-mass-gap.pdf

guide: papers
	mkdir -p .build/guide docs
	cd guide && $(LATEXMK) $(LATEX_FLAGS) -outdir=../.build/guide main.tex
	cp .build/guide/main.pdf docs/proof-guide.pdf

check: check-planar check-large-n check-three

check-papers: guide
	$(PYTHON) -B guide/check_papers.py

check-planar:
	$(PYTHON) -B 2d/planar/checks.py

check-large-n:
	$(PYTHON) -B 2d/large-n/checks.py

check-three:
	$(PYTHON) -B 3d/checks/run.py
