# Yang–Mills theory with one fundamental Higgs field

[**Start with the six-page guide**](docs/proof-guide.pdf) · [Guide source](guide/main.tex) · [Finite checks](3d/checks/README.md)

These are research drafts. The proposed continuum proofs have not received independent verification. **The infinite-volume mass gap for SU(N) with N greater than two in three dimensions remains open here.** The calculations isolate a sufficient condition and identify several spectral windows.

| Manuscript | Regime and scope | Source |
| --- | --- | --- |
| [Planar interacting model](docs/planar-higgs.pdf) | SU(N), positive physical gauge and quartic couplings, sufficiently large subtraction mass | [LaTeX and checks](2d/planar) |
| [Three-dimensional model](docs/three-dimensional-higgs.pdf) | SU(N), positive physical gauge and quartic couplings, deep Higgs regime | [LaTeX and checks](3d) |
| [Planar weak-coupling note](docs/weak-higgs.pdf) | SU(N) and U(N), Gaussian scaling as both interaction strengths go to zero | [LaTeX](2d/weak-coupling) |

Each model has one field in the fundamental representation on ℂᴺ. A Mexican-hat bare potential leaves the renormalized mass to be specified. None of these manuscripts covers every renormalized mass.

## Two dimensions

The [planar construction](2d/planar/front.tex) takes the thermodynamic limit before removing the cutoff. It treats the heat-kernel and Wilson gauge actions. The key estimates concern the [renormalized determinant](2d/planar/determinant.tex), [mixed derivatives](2d/planar/scalar.tex) and [summability with an exponential weight](2d/planar/thermodynamic.tex). The proposed gap is for the [physical reflection space](2d/planar/physical.tex). The [translation formula](2d/planar/interaction.tex) gives a strictly negative fourth variation of the conditional scalar log density and a second variation sensitive to the gauge connection. Conditioning further on the complementary scalar field gives a quartic density for one linear measurement. Its third and fourth cumulants cannot both vanish.

## Three dimensions

Here M is the tree vector scale, g_ph² is the squared physical gauge coupling and λ is the ratio of the physical quartic coupling to g_ph². The drafts take the cutoff to zero at fixed parameters with M/g_ph² sufficiently large. Studying how the result changes as M increases is a further limit.

| Result in the draft | Where to check the argument |
| --- | --- |
| SU(2) in infinite volume, with a proposed gap asymptotic to min(1, √(8λ)) M | [Nonlinear decay](3d/pins.tex), [mass estimates](3d/mass.tex), [sharper lower bound](3d/sharp_transfer.tex) and [lattice upper bound](3d/sharp_upper.tex) |
| General rank at fixed period and subsequences on growing dyadic tori | [Block energy](3d/sun_energy.tex), [mass tuning](3d/sun_formal.tex), [exact marginals](3d/sun_gas.tex), [compactness](3d/sun_local.tex) and [rotations](3d/sun_cover.tex) |
| Nonzero connected three-point functions with separated supports | [Scalar triple](3d/sun_nongaussian.tex) and [density with two currents](3d/sun_current.tex). The latter test removes both terms from the nonlinear current definition and isolates a cubic interaction in the action. |
| Obstructions to specific free-field representations | [Finite Wick polynomials](3d/sun_wick.tex) and [specified direct integrals](3d/sun_free.tex) |
| A lower bound of order M in every nonzero global charge sector and in the conjugation-odd sector of SU(3) | [Conditional correlations](3d/su3_odd.tex) and [continuum extension](3d/sun_conditional.tex). The charged space includes [fixed-resolution probes](3d/sun_baryon.tex). [Transported determinants](3d/sun_charge_band.tex) also give an upper bound of order M at each fixed nonzero charge kN for N greater than two. |
| Positive spectral weight at energies of order g_ph² for N greater than two | [Local stress](3d/sun_shear_deep.tex), [ordinary Higgs density](3d/sun_magnetic.tex) and [spectral inversion](3d/mag_spectrum.tex). The proposed normalized scalar weight in this window has order (g_ph²/M)⁸. This gives an upper bound on the gap. |
| Further scaling as M increases, with nonzero separated third cumulant | [Scalar pair and local subtractions](3d/mag_rescale.tex) and [third cumulant](3d/mag_triangle.tex). These results cover selected correlations. |
| Positive gap on fixed finite spatial sections | [Cylinders](3d/sun_cylinder.tex) and [arbitrary rectangles](3d/pure_graph.tex). The lower bound can deteriorate exponentially with area. |

## The unresolved estimate

One fundamental field leaves SU(N−1) unbroken. [Theorem 47.4](3d/sun_conditional.tex) reduces a gap in the enlarged space to exponential decay of individual closed-loop traces of the actual residual marginal at a common positive rate. The [current calculation](3d/sun_currentpole.tex) excludes a massless pole and still allows a continuous tail down to zero. The [scalar susceptibility bound](3d/sun_average.tex) holds for almost every nearby radius on a further sequence.

A different sufficient test uses the **pure** SU(N−1) Wilson limit. If the limiting ratio

$$
\frac{Z(l,2l,2l)^2}{Z(2l,2l,2l)}\le\frac75
$$

holds at one positive scale, the [transfer argument](3d/sun_pressure.tex), [massive-field comparison](3d/sun_heavy.tex) and [rotated-period calculation](3d/sun_tilt_test.tex) would give a lower bound of order g_ph² for sufficiently large M/g_ph². The inequality has not been established at any scale. The [small-torus calculation](3d/sun_small.tex) gives divergence at small sides. The deductions about [large-section masses](3d/sun_massrate.tex), [level counts](3d/sun_particles.tex) and [exponential accuracy](3d/sun_precise.tex) are conditional.

Under that same smallness hypothesis, the [periodic transfer comparison](3d/sun_thermal_match.tex) matches the coupled spectrum to the pure SU(N−1) limit as M/g_ph² tends to infinity and both spatial sides grow in gauge units. Each fixed excited index approaches the pure mass in those units. Counts below successive multiples of the mass have the same leading coefficients as in the pure theory. The [comparison with one spatial side held fixed](3d/sun_long_sections.tex) removes the aspect ratio restriction. These statements concern periodic traces. Proving equality of a local vacuum gap with the periodic mass also requires control of the local spectral weight.

The [fixed-spacing supplement](3d/residual-lattice.md) treats the fluctuating radius, a strong-coupling criterion and the large bare radius limit.

## Rebuilding and checking

Use GNU Make, latexmk and TeX Live with pdfLaTeX, Latin Modern and the extra LaTeX packages. Run `make` to regenerate all four PDFs under `docs/`. The individual targets are `make guide`, `make planar`, `make weak` and `make three`. Temporary files stay in `.build/`.

Run `make check` with Python 3, NumPy, SciPy and SymPy. Use `make check-planar` or `make check-three` for one dimension. The [3D check index](3d/checks/README.md) lists the identities and memory requirements. These tests do not prove the continuum estimates or evaluate the pure Wilson ratio.
