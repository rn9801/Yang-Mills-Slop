# Three-dimensional finite checks

Run `python3 run.py` in this directory with Python 3, NumPy, SciPy and SymPy. The runner starts each file separately with assertions enabled. Use the same directory for individual scripts, since some share functions. The Fourier inversions on grids up to 192³ and the SU(3) predictor checks need several GB of available memory.

These calculations check specific finite identities and sign conventions. The grid responses are classical coefficients. None establishes a quantum spectral gap, a continuum limit, or a rigorous error bound for all scales.

| Files with prefix `check_` and suffix `.py` | Calculation |
| --- | --- |
| `flat`, `tree` | Free blocking filters and conditional quadratic matrices in a momentum fiber |
| `energy`, `sun_energy` | Path averages, projection to the compact group, covariance, reversal and color normalization |
| `slice` | A deliberately altered gauge outside the required tree slice, showing the role of that hypothesis |
| `determinant`, `formal` | Two calculations of the quadratic mass coefficient and the split between conditional and coarse contributions |
| `stationary` | Exact rational check of the grading, marking and Taylor truncation in one variable |
| `gas`, `gas_bounds` | Gaussian rescaling, cancellation, forced coverage, exclusion and mask placement |
| `terminal`, `terminal_algebra` | Unitary coordinates, low-rank perturbations, determinant and stationary response |
| `covariance`, `sharp`, `sharp_hessian`, `pins` | Tilted free inverse, filters, nonlinear cost, Gaussian conditioning and forest identities |
| `latticegap` | Arbitrary probe bookkeeping, transfer positivity conventions and localized inverse |
| `rotations`, `tensors` | Infinitesimal variations, symmetry counts, and smooth tests |
| `interaction`, `sun_observables` | Separated scalar–current–current signs, the diagonal vector mass and the dimension of the unbroken Lie algebra |
| `triangle`, `heat_vertex`, `sun_nontriviality` | Geometry of the cubic, free vector polarizations, polynomial cancellation and the common-vertex heat integral |
| `sun_light` | Residual plaquette projection, covariance on open cubes, and the proposed low-energy spectral density |
| `sun_pressure` | Exact rational tests of the transfer purity recurrence, chart inversion, and residual tangent projections |
| `sun_entropy` | Rational enclosures for the improved sufficient partition-function test |
| `sun_skew` | Rational interval bounds for the twelve changes of side with half-period translations |
| `sun_deep`, `plane` | Changes of variables, gluing, plaquette insertions and parallel transport |
| `sun_small` | Tree determinants with prescribed holonomies and the powers of the small side |
| `sun_shear` | Free lattice curvature kernel, connected shear pair and triangle, and the gamma law for scaled energies |
| `sun_matrix`, `sun_lorentz` | Ward projection, stress matrix and invariant spectral normalizations |
| `sun_asym`, `sun_heat` | Twisted determinants, cylindrical mode sums and the thermal coefficient |
| `sun_higgs_zero` | Constant scalar integration, commutators and volume powers on shrinking tori |
| `sun_shear_flow` | Exact cancellation for two tiles, positive reflected weights on a chain, and the powers of the error estimates |
| `sun_current_twist` | Phase variation and residual coordinates at four ranks, and a test measure with no gap and finite inverse-square moment |
| `sun_currentpole` | Symbolic tests of the broken direction, transverse Yukawa derivative and inverse-square mass weight |
| `sun_tilt`, `sun_half` | Integer enclosures for the two-fifths and one-half tests on the ratio minus one. Both require the starting inequality on the actual Wilson integral. |
| `sun_shrink`, `sun_rshell` | Small-section heat coefficients and estimates used for the conditional translation-sector count |
| `pure_aspect`, `pure_aspect_four`, `pure_graph` | Rectangular gauge and scalar filters, and enumeration of bounded-slope separating surfaces on small binary masks |
| `magclass` | Exact noncommuting frame expansions and stationary response through sixth order |
| `magnetic`, `harper` | Charged spin from Wilson plaquettes, the scalar source derivative, and an open magnetic strip compared with a heat integral |
| `charge_band` | Gauge covariance, global charge, the determinant energy measure and exact Gaussian moments at three ranks |
| `sun_particles` | Rotated periods, a free Bose sum and Bernstein inversion in the conditional counting argument |
| `sharp_transfer` | Massive gauge-frame cancellation, gradient transport and the exponential walk bound in the doublet argument |
| `magnetic_spectrum` | Two and three curl contractions, the Laplace moment, and the heavy mass contact polynomial |
| `long_sections` | Pressure subtraction with a fixed side in a Gaussian determinant, dyadic rounding and Bernstein coefficients for the time grid |
| `pure_flux` | Twisted determinant computed on traceless matrices and by temporal products at ranks two through six, with all electric weights |
| `sun_area` | Conditional cancellation, information bound and trace identity on an even or odd periodic chain with gauge projection |
