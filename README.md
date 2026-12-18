# Yang–Mills theory with one fundamental Higgs field

These are working research manuscripts. The proposed continuum proofs have not been independently verified. The computational checks test specific normalizations and identities. They cannot establish a uniform mass gap.

| Draft | Scope | Source |
| --- | --- | --- |
| [Planar interacting model](docs/planar-higgs.pdf) | SU(N) in two dimensions, large subtraction mass, fixed positive gauge and scalar couplings | [LaTeX and checks](2d/planar) |
| [Planar weak-coupling limit](docs/weak-higgs.pdf) | SU(N) and U(N) in two dimensions, Gaussian scaling as both interactions go to zero | [LaTeX](2d/weak-coupling) |
| [Three-dimensional model](docs/three-dimensional-higgs.pdf) | SU(2) in the deep Higgs regime, proposed interacting limit and physical spectral bounds | [LaTeX](3d) |

Each model has exactly one Higgs field in the fundamental representation. A choice of positive physical couplings leaves the renormalized mass to be specified. None of the drafts proves a gap at arbitrary renormalized mass.

## Rebuilding

Use GNU Make, latexmk and a TeX Live installation with pdfLaTeX, Latin Modern and the extra LaTeX packages. Run `make` from the repository root to regenerate all PDFs under `docs/`. The targets `make planar`, `make weak` and `make three` rebuild individual documents. Temporary TeX files stay in `.build/`.

Run `make check` with Python 3, NumPy and SciPy to run the finite-dimensional checks.
