# Yang–Mills theory with one fundamental Higgs field

[**2D large-N guide and calculator**](2d/large-n) · [Guide to the fixed-rank and 3D papers](docs/proof-guide.pdf) · [Guide source](guide/main.tex) · [3D finite checks](3d/checks/README.md)

These are research drafts. The proposed continuum proofs have not received independent verification. **The infinite-volume mass gap for SU(N) with N greater than two in three dimensions remains open here.** The calculations isolate a sufficient condition and identify several spectral windows.

## Four manuscripts

| Manuscript | What it covers | LaTeX |
| --- | --- | --- |
| [Two dimensions](docs/planar-higgs.pdf) | The interacting SU(N) model at sufficiently large subtraction mass | [Planar paper](2d/planar/main.tex) |
| [Two dimensions at large N](docs/planar-large-n.pdf) | Continuum Wilson loops, Higgs-ended lines, the Brownian bridge formula and the Makeenko–Migdal equations | [Large-N paper](2d/large-n/main.tex) |
| [Three dimensions I](docs/three-dimensional-higgs.pdf) | Continuum construction at general rank, Euclidean covariance, the SU(2) gap and principal tests of the interaction | [Paper I](3d/main.tex) |
| [Three dimensions II, work in progress](docs/higher-rank-mass-gap.pdf) | The higher-rank gap problem, charged and neutral spectral bounds, finite sections and further non-Gaussianity tests | [Paper II](3d/progress.tex) |

Paper I can be read independently. In Paper II a reference such as “Theorem I.26.1” points to Paper I. Download both PDFs into the same directory to follow those links in a compatible reader. Paper II opens with [a summary of what remains to be proved](3d/progress_front.tex).

Each model has one field in the fundamental representation on ℂᴺ. Both physical interaction strengths stay positive. A bare Mexican hat leaves the renormalized mass to be specified. None of these manuscripts covers every renormalized mass.

## Two dimensions

The [large-N manuscript](docs/planar-large-n.pdf) takes the rank and volume to infinity and the mesh to zero with one fundamental scalar and the heat-kernel gauge action. At sufficiently large subtraction mass the proposed limit factorizes. A closed loop has the pure planar master value. A Higgs-ended line is computed by closing it with a renormalized Brownian bridge and integrating over its duration. The paper derives a [local crossing equation](2d/large-n/crossing.tex) for both observables. The [reader's guide](2d/large-n) explains the scaling and the continuum-first statement. It includes examples of calculating a loop from its vertices and finding how shared segments with the return chord affect a line at large mass.

The [planar construction](2d/planar/front.tex) takes the thermodynamic limit before removing the cutoff. It treats the heat-kernel and Wilson gauge actions. The key estimates concern the [renormalized determinant](2d/planar/determinant.tex), [mixed derivatives](2d/planar/scalar.tex) and [summability with an exponential weight](2d/planar/thermodynamic.tex). The proposed gap is for the [physical reflection space](2d/planar/physical.tex). The [translation formula](2d/planar/interaction.tex) gives a strictly negative fourth variation of the conditional scalar log density and a second variation sensitive to the gauge connection. Conditioning further on the complementary scalar field gives a quartic density for one linear measurement. Its third and fourth cumulants cannot both vanish.

The [archived weak-coupling note](docs/weak-higgs.pdf) and [its source](2d/weak-coupling) describe a separate Gaussian scaling for SU(N) and U(N) as both interaction strengths go to zero.

## Three dimensions I

Here M is the tree vector scale, g_ph² is the squared physical gauge coupling and λ is the ratio of the physical quartic coupling to g_ph². The drafts take the cutoff to zero at fixed parameters with M/g_ph² sufficiently large. Studying how the result changes as M increases is a further limit.

| Result in the draft | Where to check the argument |
| --- | --- |
| SU(2) in infinite volume, with a proposed gap asymptotic to min(1, √(8λ)) M | [Nonlinear decay](3d/pins.tex), [mass estimates](3d/mass.tex), [sharper lower bound](3d/sharp_transfer.tex) and [lattice upper bound](3d/sharp_upper.tex) |
| General rank at fixed period and subsequences on growing dyadic tori | [Block energy](3d/sun_energy.tex), [mass tuning](3d/sun_formal.tex), [exact marginals](3d/sun_gas.tex), [compactness](3d/sun_local.tex) and [rotations](3d/sun_cover.tex) |
| Nonzero connected three-point functions with separated supports | [Scalar triple](3d/sun_nongaussian.tex) and [density with two currents](3d/sun_current.tex). The latter test removes both terms from the nonlinear current definition and isolates a cubic interaction in the action. |
| Exclusion of a class of free-field representations | [Short-distance scalar pair](3d/sun_scalar.tex), [reflected norm](3d/wick_kinematics.tex) and [specified direct integrals](3d/sun_free.tex) |

## Three dimensions II

| Result in the draft | Where to check the argument |
| --- | --- |
| Further interaction tests | [Doublet triangle](3d/triangle.tex), [Wick polynomial bounds](3d/wick.tex), [finite differences at general rank](3d/sun_wick.tex), [short-distance current](3d/sun_uvcurrent.tex) and [charged Ward identities](3d/sun_baryon.tex) |
| A lower bound of order M in every nonzero global charge sector and in the conjugation-odd sector of SU(3) | [Conditional correlations](3d/su3_odd.tex) and [continuum extension](3d/sun_conditional.tex). The charged space includes [fixed-resolution probes](3d/sun_baryon.tex). [Transported determinants](3d/sun_charge_band.tex) also give an upper bound of order M at each fixed nonzero charge kN for N greater than two. |
| Positive spectral weight at energies of order g_ph² for N greater than two | [Local stress](3d/sun_shear_deep.tex), [ordinary Higgs density](3d/sun_magnetic.tex) and [spectral inversion](3d/mag_spectrum.tex). The proposed normalized scalar weight in this window has order (g_ph²/M)⁸. This gives an upper bound on the gap. |
| Further scaling as M increases, with nonzero separated third cumulant | [Scalar pair and local subtractions](3d/mag_rescale.tex) and [third cumulant](3d/mag_triangle.tex). These results cover selected correlations. |
| Clustering limits selected by distant weights | [Vacuum components](3d/sun_vacua.tex). The selection preserves Euclidean covariance, reflection positivity and the two cubic tests. The proof gives no decay rate. |
| A test using entropy per unit area | [Thermal pressure and positive energies](3d/sun_area.tex). This route allows a subextensive contribution to the logarithm of a trace. The required entropy bound is open. |
| Small tori in sectors of prescribed magnetic flux | [Twists and electric characters](3d/pure_flux.tex). A primitive twist removes the flat directions. In the ordinary problem projecting onto the neutral electric character leaves the small-side divergence. |
| Positive gap on fixed finite spatial sections | [Cylinders](3d/sun_cylinder.tex) and [arbitrary rectangles](3d/pure_graph.tex). The lower bound can deteriorate exponentially with area. |

### Provisional arguments in Paper II

The part titled *Further estimates awaiting review* collects recently drafted arguments. Earlier parts do not rely on them. They include [sharper charged thresholds](3d/chargedsharp.tex), [thermal fractions](3d/chargedthermal.tex), [inverse scalar mass moments](3d/mag_trace.tex), [pressure limits](3d/sun_area_limit.tex), [localized gradients](3d/sun_area_gradient.tex), [momentum bounds](3d/sun_boost.tex), [spatial inequalities](3d/pure_thermal_slope.tex), [local screening](3d/sun_screen.tex) and [the residual density in large volumes](3d/sun_fullres.tex). These arguments still need a mathematical audit, particularly the factorization at the boundaries of thermal slabs and the estimates uniform in the spatial volume.

### The unresolved estimate

One fundamental field leaves SU(N−1) unbroken. [The residual loop criterion](3d/sun_conditional.tex) reduces a gap in the enlarged space to exponential decay of individual closed-loop traces of the actual residual marginal at a common positive rate. The [current calculation](3d/sun_currentpole.tex) excludes a massless pole and still allows a continuous tail down to zero. The [scalar susceptibility bound](3d/sun_average.tex) holds for almost every nearby radius on a further sequence.

A different sufficient test uses the **pure** SU(N−1) Wilson limit. If the limiting ratio

$$
\frac{Z(l,2l,2l)^2}{Z(2l,2l,2l)}\le\frac32
$$

holds at one positive scale, the [transfer argument](3d/sun_pressure.tex), [massive-field comparison](3d/sun_heavy.tex) and [rotated trace bounds](3d/sun_half.tex) would give a lower bound of order g_ph² for sufficiently large M/g_ph². The [integer certificate](3d/checks/check_sun_half.py) verifies the conditional propagation of this bound. The inequality for the Wilson integral has not been established at any scale. The [small-torus calculation](3d/sun_small.tex) gives divergence at small sides. The deductions about [large-section masses](3d/sun_massrate.tex), [level counts](3d/sun_particles.tex) and [exponential accuracy](3d/sun_precise.tex) are conditional.

Under that same smallness hypothesis, the [periodic transfer comparison](3d/sun_thermal_match.tex) matches the coupled spectrum to the pure SU(N−1) limit as M/g_ph² tends to infinity and both spatial sides grow in gauge units. Each fixed excited index approaches the pure mass in those units. Counts below successive multiples of the mass have the same leading coefficients as in the pure theory. The [comparison with one spatial side held fixed](3d/sun_long_sections.tex) removes the aspect ratio restriction. These statements concern periodic traces. Proving equality of a local vacuum gap with the periodic mass also requires control of the local spectral weight.

The [fixed-spacing supplement](3d/residual-lattice.md) treats the fluctuating radius, a strong-coupling criterion and the large bare radius limit.

## Rebuilding and checking

Use GNU Make, Python 3.9 or newer, latexmk and TeX Live with pdfLaTeX, Latin Modern and the extra LaTeX packages. Run `make papers` for the four manuscripts or `make` for the manuscripts, guide and archived note. The individual targets are `make planar`, `make large-n`, `make core` and `make progress`. The last also builds Paper I to import the cross-references. `make three` builds the two 3D papers. PDFs are under `docs/` and temporary files stay in `.build/`.

Run `make check-papers` with PyMuPDF 1.26 to verify the source split and PDF links. The six-page guide gets its theorem numbers from the fixed-rank planar paper and the two 3D manuscripts.

Run `make check` with Python 3, NumPy, SciPy and SymPy. The individual targets are `make check-planar`, `make check-large-n` and `make check-three`. The [3D check index](3d/checks/README.md) lists the identities and memory requirements. These tests do not prove the continuum estimates or evaluate the pure Wilson ratio.
