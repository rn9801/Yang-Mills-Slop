# Building and checking the manuscripts

[Collection](README.md) · [Build targets](Makefile) · [Document checks](guide/check_papers.py) · [Three-dimensional diagnostics](3d/checks/README.md)

The typeset papers and [reading guide](docs/proof-guide.pdf) are included in [docs](docs/). Building is optional for readers. Run the commands below from the root of a checkout or an extracted source archive. The build uses local sources and inline bibliographies.

## Requirements

- GNU Make, `latexmk` and TeX Live with pdfLaTeX. The sources use Latin Modern, AMS math and theorem packages, `mathtools`, `microtype`, `mathrsfs`, `enumitem`, TikZ, `fancyhdr`, `bookmark`, `hyperref` and `xr-hyper`. On Debian-family systems the usual packages are `latexmk`, `texlive-latex-extra`, `texlive-pictures`, `texlive-fonts-recommended` and `lmodern`.
- Python 3 for the 3D cross-reference exporter. Document checks additionally use PyMuPDF 1.26. The finite mathematical checks use NumPy, SciPy and SymPy.
- The tested environment used Python 3.12, latexmk 4.86, pdfTeX 1.40.26, PyMuPDF 1.26.6, NumPy 2.3.5, SciPy 1.17.0 and SymPy 1.14.0. These versions record the build environment. Other versions can give different line breaks or numerical roundoff.

To install just the Python dependencies in a virtual environment on a Unix-like system, run

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install 'PyMuPDF>=1.26,<1.27' numpy scipy sympy
```

## Build targets

```sh
make
make check-papers
make check
```

`make` builds the manuscripts and guide. `make papers` omits the guide. Generated auxiliary files stay in `.build/`. Each target copies the completed PDF to `docs/`. The default `PYTHON` is `python3` and `LATEXMK` is `latexmk`. Both can be overridden, for example with `make PYTHON=.venv/bin/python check-papers`.

| Target | Entry point | PDF |
| --- | --- | --- |
| `make planar` | [2D fixed rank](2d/planar/main.tex) | [planar-higgs.pdf](docs/planar-higgs.pdf) |
| `make large-n` | [2D large N](2d/large-n/main.tex) | [planar-large-n.pdf](docs/planar-large-n.pdf) |
| `make weak` | [Archived Gaussian note](2d/weak-coupling/weak-higgs.tex) | [weak-higgs.pdf](docs/weak-higgs.pdf) |
| `make core` | [3D Paper I](3d/main.tex) | [three-dimensional-higgs.pdf](docs/three-dimensional-higgs.pdf) |
| `make progress` | [3D Paper II](3d/progress.tex) | [higher-rank-mass-gap.pdf](docs/higher-rank-mass-gap.pdf) |
| `make determinant` | [Determinant loops](pure-gauge/determinant-Wilson.tex) with [Appendix C](pure-gauge/unitary-trace-lemma.tex) | [determinant-Wilson.pdf](docs/determinant-Wilson.pdf) |
| `make gapless` | [Two-slab test](pure-gauge/unitary-gaplessness.tex) | [unitary-gaplessness.pdf](docs/unitary-gaplessness.pdf) |
| `make weak-scales` | [SU(N) on growing scales](pure-gauge/SU-N-weak-coupling-note.tex) | [SU-N-weak-coupling-note.pdf](docs/SU-N-weak-coupling-note.pdf) |
| `make phases` | [SU(N) phase bounds](pure-gauge/SU-N-phase-transitions.tex) | [SU-N-phase-transitions.pdf](docs/SU-N-phase-transitions.pdf) |
| `make guide` | [Guide to the arguments](guide/main.tex) | [proof-guide.pdf](docs/proof-guide.pdf) |

`make pure` builds all four pure-gauge papers. `make three` builds the 3D pair. Paper II depends on Paper I. The [exporter](3d/paper_refs.py) prefixes the first paper’s numbered references with “I.” and preserves the PDF destinations. Keep both files together when reading locally. Browser PDF viewers sometimes disable links to other files. The guide imports numbered references from the built papers and links to the source files on GitHub.

## What the checks cover

### Documents

`make check-papers` rebuilds the collection and runs the [offline document checker](guide/check_papers.py). It reads the final LaTeX recorder files, logs and auxiliary files. It checks that every manuscript source is used, the shared 3D inputs are limited to the preamble and bibliography, the trace lemma belongs only to the determinant paper, and each citation key has a corresponding bibliography entry and PDF destination. It flags unused entries, unresolved references and overfull boxes.

The checker compares each published PDF to the local build, inspects bookmarks, follows internal page links and checks Paper II’s named destinations against Paper I. It checks repository links against local paths, including section links in Markdown. External URLs receive a syntax check only. A valid URL or citation key does not establish that a cited source proves the claim in question. PDF timestamps and identifiers may differ across builds.

### Finite mathematical diagnostics

Run `make check` sequentially with several GB of available memory. The 3D suite uses Fourier grids up to $192^3$. The Makefile limits numerical-library threads. Use the individual targets for shorter checks.

| Target | Main checks |
| --- | --- |
| [`make check-planar`](2d/planar/checks.py) | Lie algebra normalization, refinement, Ward cancellation, covariance transport, conditional scalar translations and cumulants. |
| [`make check-large-n`](2d/large-n/checks.py) | Face words, free cumulants, local crossing derivatives, rank contractions, subtraction constants and the straight-line and chord calculations. See the [examples](2d/large-n/README.md). |
| [`make check-three`](3d/checks/README.md) | The [runner](3d/checks/run.py) executes the separate 3D scripts, including finite mass and interaction calculations and the conditional propagation of the Wilson-ratio estimate. |
| `make check-pure` | [Cube paths, slab responses, charge flows and the static potential](pure-gauge/checks.py), followed by [Gaussian blocking and partial masks](pure-gauge/check_block.py) at selected momenta. |

The checks can find failures of identities, signs, normalization or numerical implementations. They do not prove continuum convergence, uniformity of a multiscale iteration or a mass gap. In particular they do not evaluate the unproved [three-dimensional Wilson ratio](3d/README.md#the-unresolved-estimate).
