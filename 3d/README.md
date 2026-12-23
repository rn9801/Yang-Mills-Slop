# Yang–Mills theory with one fundamental Higgs field in three dimensions

[Collection](../README.md) · [Guide to the arguments](../docs/proof-guide.pdf) · [Fixed-spacing supplement](residual-lattice.md) · [Finite checks](checks/README.md)

| Manuscript | Read | Scope |
| --- | --- | --- |
| I. *Continuum limits with one fundamental Higgs field and the mass gap for SU(2)* | [PDF](../docs/three-dimensional-higgs.pdf) · [Source](main.tex) · [Introduction](front.tex) | Joint Schwinger distributions of the Higgs density and current at fixed rank. The SU(2) gap is for the space they generate. |
| II. *The higher-rank mass gap problem with one fundamental Higgs field* | [PDF](../docs/higher-rank-mass-gap.pdf) · [Source](progress.tex) · [Introduction](progress_front.tex) | Work in progress. Charged sectors in an enlarged space, residual loop correlations and spectral weight in the ordinary density. |

**What the continuum limit specifies.** Paper I takes limits of all smeared Euclidean correlations of the scalar density and the global phase current, including the full custodial current for SU(2). The [source prescription](setup.tex) shifts the density and fixes the contact term when two current insertions coincide. Reflection positivity gives a Hilbert space and its time evolution. A joint probability measure for a continuum gauge potential and an elementary scalar is outside this claim.

Paper II retains that space and [adjoins observables at fixed physical resolutions](sun_conditional.tex) along a further subsequence. These include transported determinants carrying nonzero charge and traces of loops of the residual links. The charge bounds refer to this enlargement. The low-energy spectral weight is already visible in the original scalar density.

The papers concern the deep Higgs regime. Both physical couplings are positive. The cutoff limit at fixed physical parameters and a further large-mass limit are distinct steps.

A unit vector in the fundamental representation has stabilizer SU(N−1). For SU(2) this group is trivial. For $N>2$ the gauge directions in the stabilizer have no quadratic Higgs mass. The central question is whether the remaining gauge-invariant excitations have an energy threshold strictly above zero in infinite volume. **This question remains open in these manuscripts.**

Read Paper I independently. In Paper II a reference prefixed by “I.” points to Paper I. Keep the two PDFs together under their original filenames to follow these links in a compatible reader. Each paper has its own bibliography, generated from a [shared source](references.tex). The tables below link to the argument for each claim.

## Paper I · Continuum limits and the doublet gap

Here $M$ is the tree-level vector mass scale, $g_{\rm ph}^2$ is the squared physical gauge coupling and $\lambda$ is the ratio of the physical quartic coupling to $g_{\rm ph}^2$. The drafts take the cutoff to zero at fixed parameters with $M/g_{\rm ph}^2$ sufficiently large. Studying how the result changes as $M$ increases is a further limit.

| Result in the draft | Where to check the argument |
| --- | --- |
| SU(2) in infinite volume, with a proposed gap asymptotic to $`\min(1,\sqrt{8\lambda})\,M`$ | [Nonlinear decay](pins.tex), [mass estimates](mass.tex), [sharper lower bound](sharp_transfer.tex) and [lattice upper bound](sharp_upper.tex) |
| General rank at fixed period and subsequences on growing dyadic tori | [Block energy](sun_energy.tex), [mass tuning](sun_formal.tex), [exact marginals](sun_gas.tex), [compactness](sun_local.tex) and [rotations](sun_cover.tex) |
| Nonzero connected three-point functions with separated supports | [Scalar triple](sun_nongaussian.tex) and [density with two currents](sun_current.tex). The latter test removes both terms from the nonlinear current definition and isolates a cubic interaction in the action. |
| Exclusion of a class of free-field representations | [Short-distance scalar pair](sun_scalar.tex), [reflected norm](wick_kinematics.tex) and [specified direct integrals](sun_free.tex) |

## Paper II · The higher-rank gap problem

| Result in the draft | Where to check the argument |
| --- | --- |
| Further interaction tests | [Doublet triangle](triangle.tex), [Wick polynomial bounds](wick.tex), [finite differences at general rank](sun_wick.tex), [short-distance current](sun_uvcurrent.tex) and [charged Ward identities](sun_baryon.tex) |
| A lower bound of order $M$ in every nonzero global charge sector and in the conjugation-odd sector of SU(3) | [Conditional correlations](su3_odd.tex) and [continuum extension](sun_conditional.tex). The charged space includes [fixed-resolution probes](sun_baryon.tex). [Transported determinants](sun_charge_band.tex) also give an upper bound of order $M$ at each fixed nonzero charge $kN$ for $N>2$. |
| Positive spectral weight at energies of order $g_{\rm ph}^2$ for $N>2$ | [Local stress](sun_shear_deep.tex), [ordinary Higgs density](sun_magnetic.tex) and [spectral inversion](mag_spectrum.tex). The proposed normalized scalar weight in this window has order $(g_{\rm ph}^2/M)^8$. This gives an upper bound on the gap. |
| Further scaling as $M$ increases, with nonzero separated third cumulant | [Scalar pair and local subtractions](mag_rescale.tex) and [third cumulant](mag_triangle.tex). These results cover selected correlations. |
| Clustering limits selected by distant weights | [Vacuum components](sun_vacua.tex). The selection preserves Euclidean covariance, reflection positivity and the two cubic tests. The proof gives no decay rate. |
| A test using entropy per unit area | [Thermal pressure and positive energies](sun_area.tex). This route allows a subextensive contribution to the logarithm of a trace. The required entropy bound is open. |
| Small tori in sectors of prescribed magnetic flux | [Twists and electric characters](pure_flux.tex). A primitive twist removes the flat directions. In the ordinary problem projecting onto the neutral electric character leaves the small-side divergence. |
| Positive gap on fixed finite spatial sections | [Cylinders](sun_cylinder.tex) and [arbitrary rectangles](pure_graph.tex). The lower bound can deteriorate exponentially with area. |

### Provisional arguments in Paper II

The part titled *Further estimates awaiting review* collects arguments that the earlier parts do not require. It includes [sharper charged thresholds](chargedsharp.tex), [thermal fractions](chargedthermal.tex), [inverse scalar mass moments](mag_trace.tex), [pressure limits](sun_area_limit.tex), [localized gradients](sun_area_gradient.tex), [momentum bounds](sun_boost.tex), [spatial inequalities](pure_thermal_slope.tex), [local screening](sun_screen.tex) and [the residual density in large volumes](sun_fullres.tex). These arguments still need a mathematical audit, particularly the factorization at the boundaries of thermal slabs and the estimates uniform in the spatial volume.

### The unresolved estimate

One fundamental field leaves SU(N−1) unbroken. [The residual loop criterion](sun_conditional.tex) reduces a gap in the enlarged space to exponential decay of individual closed-loop traces of the actual residual marginal at a common positive rate. The [current calculation](sun_currentpole.tex) excludes a massless pole and still allows a continuous tail down to zero. The [scalar susceptibility bound](sun_average.tex) holds for almost every nearby radius on a further sequence.

A different sufficient test uses the **pure** SU(N−1) Wilson limit. Write $Z$ for the periodic partition function, with the first argument the temporal period. The extensive free energy cancels in the ratio for doubling time. If the limiting ratio

```math
\frac{Z(\ell,2\ell,2\ell)^2}{Z(2\ell,2\ell,2\ell)}\le\frac32
```

holds at one positive scale, the [transfer argument](sun_pressure.tex), [massive-field comparison](sun_heavy.tex) and [rotated trace bounds](sun_half.tex) would give a lower bound of order $g_{\rm ph}^2$ for sufficiently large $M/g_{\rm ph}^2$. The [integer certificate](checks/check_sun_half.py) verifies the conditional propagation of this bound. The inequality for the Wilson integral has not been established at any scale. The [small-torus calculation](sun_small.tex) gives divergence at small sides. The deductions about [large-section masses](sun_massrate.tex), [level counts](sun_particles.tex) and [exponential accuracy](sun_precise.tex) are conditional.

Under that same smallness hypothesis, the [periodic transfer comparison](sun_thermal_match.tex) matches the coupled spectrum to the pure SU(N−1) limit as $M/g_{\rm ph}^2$ tends to infinity and both spatial sides grow in gauge units. Each fixed excited index approaches the pure mass in those units. Counts below successive multiples of the mass have the same leading coefficients as in the pure theory. The [comparison with one spatial side held fixed](sun_long_sections.tex) removes the aspect ratio restriction. These statements concern periodic traces. Proving equality of a local vacuum gap with the periodic mass also requires control of the local spectral weight.

### Separate lattice tests

The [fixed-spacing supplement](residual-lattice.md) treats the fluctuating radius, a strong-coupling criterion and the large bare radius limit. Its comparison test (5) is imposed on the exact compact marginal. Equation (11) asks for such control along the continuum trajectory. A second [one-scale comparison](sun_terminal.tex) acts on the finite-range reference law in Paper II. These are separate sufficient criteria, each with its own outstanding estimate.

### Checking the arguments

See the [finite check index](checks/README.md) for the algebra, discretizations and numerical diagnostics covered by the scripts. The [build guide](../BUILDING.md) explains the reference import between the two papers and the limits of automated verification.
