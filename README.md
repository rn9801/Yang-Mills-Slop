# Yang–Mills theory with one fundamental Higgs field

These are working research manuscripts. The proposed continuum proofs have not been independently verified. The computational checks test specific normalizations and identities. They cannot establish a uniform mass gap.

| Draft | Scope | Source |
| --- | --- | --- |
| [Planar interacting model](docs/planar-higgs.pdf) | SU(N) in two dimensions, large subtraction mass, fixed positive gauge and scalar couplings | [LaTeX and checks](2d/planar) |
| [Planar weak-coupling limit](docs/weak-higgs.pdf) | SU(N) and U(N) in two dimensions, Gaussian scaling as both interactions go to zero | [LaTeX](2d/weak-coupling) |
| [Three-dimensional model](docs/three-dimensional-higgs.pdf) | SU(N) in the deep Higgs regime, proposed interacting subsequences and a mass-gap argument for SU(2) | [LaTeX](3d) |

Each model has exactly one Higgs field in the fundamental representation. A choice of positive physical couplings leaves the renormalized mass to be specified. None of the drafts proves a gap at arbitrary renormalized mass.

## Three-dimensional result and open question

Pages 1–3 of the 3D manuscript give the scope and guide. Parts I–IV study the fully broken doublet. Part V extends the ultraviolet calculation and the proposed subsequential limits to each fixed N. Part VI tests separated two- and three-point functions and compares them with the predictions of finite local Wick polynomials of free scalar and massive Proca fields. Part VII studies the energy spectrum.

**The full gap for N greater than two is open in this draft.** A single fundamental field leaves an SU(N−1) subgroup unbroken. The last section gives a sufficient mixing condition at one physical scale. Its hypothesis has not been verified. Nonzero correlations and spectral weight near two specific energies place no lower bound on all other excitations.

## Rebuilding

Use GNU Make, latexmk and a TeX Live installation with pdfLaTeX, Latin Modern and the extra LaTeX packages. Run `make` from the repository root to regenerate all PDFs under `docs/`. The targets `make planar`, `make weak` and `make three` rebuild individual documents. Temporary TeX files stay in `.build/`.

Run `make check` with Python 3, NumPy and SciPy to run the finite-dimensional checks.
