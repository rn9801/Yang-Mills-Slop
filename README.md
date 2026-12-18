# Yang–Mills theory with one fundamental Higgs field

These are working research manuscripts. The proposed continuum proofs have not been independently verified. The computational checks test specific normalizations and identities. They cannot establish a uniform mass gap.

| Draft | Scope | Source |
| --- | --- | --- |
| [Planar interacting model](docs/planar-higgs.pdf) | SU(N) in two dimensions, large subtraction mass, fixed positive gauge and scalar couplings | [LaTeX and checks](2d/planar) |
| [Planar weak-coupling limit](docs/weak-higgs.pdf) | SU(N) and U(N) in two dimensions, Gaussian scaling as both interactions go to zero | [LaTeX](2d/weak-coupling) |
| [Three-dimensional model](docs/three-dimensional-higgs.pdf) | SU(N) in the deep Higgs regime, proposed interacting subsequences and a mass-gap argument for SU(2) | [LaTeX](3d) |

Each model has exactly one Higgs field in the fundamental representation. A choice of positive physical couplings leaves the renormalized mass to be specified. None of the drafts proves a gap at arbitrary renormalized mass.

## Three-dimensional result and open question

The opening pages of the [3D manuscript](docs/three-dimensional-higgs.pdf) give the scope and guide. Parts I–IV treat the fully broken doublet. Parts V–VI extend the ultraviolet argument and propose non-Gaussian subsequential limits for each fixed N. The checks include a separated three-point function isolating the cubic interaction, an obstruction to representations by specified Wick polynomials of free fields, and charged determinant probes at a fixed resolution.

**The full gap for N greater than two is open in this draft.** One fundamental field leaves SU(N−1) unbroken. Parts VII–VIII locate positive spectral weight of order the squared gauge coupling in the full lattice and enlarged continuum spaces. This gives an upper bound on the gap. The conditional estimates give a lower bound of order the Higgs scale for every nonzero global charge in a space containing the fixed-resolution determinants. They give the same lower bound for the conjugation-odd sector of SU(3), which includes the phase current. For the remaining low energies the draft gives a test involving single loops of the actual residual marginal.

At every rank the current argument gives a finite inverse-square mass moment. This rules out a massless current pole, while allowing a continuous tail down to zero. The scalar susceptibility argument applies at almost every nearby radius on a further sequence of cutoffs.

Part VIII reduces a sufficient gap test to a ratio of pure SU(N−1) Wilson partition functions. If the limiting ratio `Z(l,2l,2l)^2 / Z(2l,2l,2l)` is at most 7/5 at one physical scale, the argument gives a gap of order the squared physical gauge coupling from below for sufficiently large Higgs scale. The half-period translation argument gives 11/8, improved to 7/5 for the pure limit by rotating the period lattice. Neither threshold has been established at any scale. The ratio diverges on small tori. Part IX studies small tori and thermal spectra. It also derives the limiting first transfer energy on large pure sections conditional on the ratio tending to one. Part X gives auxiliary estimates for the residual gauge field.

Parts XI–XII treat the full spectrum when the spatial torus is kept finite as the cutoff is removed. The proposed lower bound applies to arbitrary rectangular sections and can decay exponentially with area. For sections with both sides bounded above and below in units of the inverse squared gauge coupling, the first thermal gap is bounded above and below by positive multiples of the squared gauge coupling as the Higgs scale increases. These bounds give no uniform lower bound as that side tends to infinity.

The local shear-stress calculations in Parts VII–VIII are independent of the partition-function test. The separated pair and triple detect the N(N−2) unbroken directions at distances between the Higgs scale and the gauge scale. The pair can also be followed to energies of order the squared gauge coupling using the local stress alone. The three-point coefficient has a Gaussian Wick explanation at this order. The separate density–current–current calculation in Part VI tests the interaction.

A [fixed-spacing supplement](3d/residual-lattice.md) covers the fluctuating radius, a strong-coupling criterion and the limit of large bare radius.

## Rebuilding

Use GNU Make, latexmk and a TeX Live installation with pdfLaTeX, Latin Modern and the extra LaTeX packages. Run `make` from the repository root to regenerate all PDFs under `docs/`. The targets `make planar`, `make weak` and `make three` rebuild individual documents. Temporary TeX files stay in `.build/`.

Run `make check` with Python 3, NumPy, SciPy and SymPy. Use `make check-planar` or `make check-three` for one dimension. See the [3D check index](3d/checks) for what each script exercises and the memory requirements.
