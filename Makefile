LATEXMK ?= latexmk
LATEX_FLAGS = -pdf -halt-on-error -interaction=nonstopmode -file-line-error
PYTHON ?= python3
export OPENBLAS_NUM_THREADS = 1
export OMP_NUM_THREADS = 1

PURE_TARGETS = determinant gapless weak-scales phases
.PHONY: all papers planar large-n weak three core progress pure $(PURE_TARGETS) guide
.PHONY: check check-papers check-planar check-large-n check-three check-pure

all: guide
papers: planar large-n weak three pure
three: core progress
pure: $(PURE_TARGETS)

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

# Appendix C is an input of determinant-Wilson.tex, with no separate PDF.
determinant: STEM = determinant-Wilson
gapless: STEM = unitary-gaplessness
weak-scales: STEM = SU-N-weak-coupling-note
phases: STEM = SU-N-phase-transitions
$(PURE_TARGETS):
	mkdir -p .build/$(STEM) docs
	cd pure-gauge && $(LATEXMK) $(LATEX_FLAGS) -outdir=../.build/$(STEM) $(STEM).tex
	cp .build/$(STEM)/$(STEM).pdf docs/$(STEM).pdf

guide: papers
	mkdir -p .build/guide docs
	cd guide && $(LATEXMK) $(LATEX_FLAGS) -outdir=../.build/guide main.tex
	cp .build/guide/main.pdf docs/proof-guide.pdf

check: check-planar check-large-n check-three check-pure

check-papers: guide
	$(PYTHON) -B guide/check_papers.py

check-planar:
	$(PYTHON) -B 2d/planar/checks.py

check-large-n:
	$(PYTHON) -B 2d/large-n/checks.py

check-three:
	$(PYTHON) -B 3d/checks/run.py

check-pure:
	$(PYTHON) -B pure-gauge/checks.py
	$(PYTHON) -B pure-gauge/check_block.py
