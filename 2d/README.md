# Yang–Mills–Higgs theory in the plane

[Collection](../README.md) · [Guide to the arguments](../docs/proof-guide.pdf) · [Large-N examples and calculators](large-n/README.md) · [Build instructions](../BUILDING.md)

All three manuscripts use one complex fundamental field. They ask different questions about the cutoff limit. In the fixed-rank paper “planar” refers to the two-dimensional domain. The large-N paper also sends the number of colours to infinity.

| Manuscript | Parameters held fixed | Limits and proposed conclusions |
| --- | --- | --- |
| [Interacting planar theory](../docs/planar-higgs.pdf) · [Source](planar/main.tex) | Finite $N\ge2$, positive physical gauge and quartic couplings, sufficiently large subtraction mass | Volume first, then mesh. A common continuum law for SU(N) heat-kernel and Wilson actions, interaction tests and a physical gap. |
| [Wilson loops and Higgs lines at large N](../docs/planar-large-n.pdf) · [Source](large-n/main.tex) | Area coupling $\alpha>0$, quartic parameter $v>0$, sufficiently large rank-independent subtraction mass | Heat-kernel SU(N). Along the specified dyadic grids the volume and rank grow while the mesh vanishes at arbitrary relative rates. Tested observables factorize. |
| [Archived weak-coupling note](../docs/weak-higgs.pdf) · [Source](weak-coupling/weak-higgs.tex) | Finite rank and two physical mass scales | Wilson SU(N) or U(N). The preferred radius grows, both couplings vanish and the limit is Gaussian. |

All three are unsigned drafts awaiting independent review. The archived scaling is included to make the change of regime explicit.

## Fixed rank and positive physical couplings

The [introduction](planar/front.tex) explains why the bare minimum of the quartic potential does not identify the renormalized mass. The [lattice conventions](planar/setting.tex) specify the subtractions. Read the proof in three stages.

1. The [gauge construction](planar/gauge.tex) separates a transverse Gaussian contribution in each physical cell. A [Ward cancellation](planar/ward.tex) controls the [renormalized determinant](planar/determinant.tex).
2. [Mixed scalar derivatives](planar/scalar.tex) enter the [activity estimates](planar/activity.tex). The [thermodynamic argument](planar/thermodynamic.tex) needs summability with an exponential weight that survives removal of the cutoff.
3. [Reflection positivity](planar/physical.tex) transfers decay to the physical state space. The [conditional translation formula](planar/interaction.tex) gives a strictly negative fourth variation of the scalar log density and a second variation sensitive to the connection. These are tests of interaction separate from the spectral estimate.

## Changing the rank

The [comparison of conventions](planar/su.tex) identifies the parameters of the heat-kernel actions in common length units. With $\phi$ the fixed-rank scalar and $z$ the complex field of the [large-N model](large-n/model.tex), the conversion is

```math
\phi=\sqrt{2}\,z,\qquad
g^2=\frac{\alpha}{2N},\qquad
\lambda=\frac{v}{8N}.
```

The smallness estimates for the fixed-rank expansion deteriorate under this substitution. The large-N argument uses [concentration for the pure gauge field](large-n/master.tex), [control of the change of measure](large-n/tilt.tex) and [a separate argument for the endpoints](large-n/lines.tex). Its continuum-first formulation treats the specified periodic cluster laws. Uniqueness of the full continuum state at each rank is unnecessary for the stated large-N observables.

For a closed path one evaluates a word in the bounded faces. For an open path one closes it with a polygonal return bridge, renormalizes the mean and integrates over the duration. The random observables with scalar endpoints are tested in both endpoints. The limiting kernel has a formula off the diagonal. The [crossing equation](large-n/crossing.tex) differentiates a local deformation with endpoints fixed.

The [worked examples](large-n/README.md) include a self-intersecting polygon, a shared return chord, straight lines at two mass scales and the precise crossing convention. The [proof map](large-n/map.tex) links the calculations to the estimates they require.

## Vanishing couplings

The [archived note](weak-coupling/weak-higgs.tex) uses $v=a^{-12}$ for the preferred radius, $g=\mu/v$ and $\lambda=m^2/(8v^2)$. Here $v$ has a different meaning from the large-N quartic parameter. The proposed Gaussian law consists of a radial scalar, $2N-1$ massive vector fields and curvature white noise in the stabilizer algebra. The note uses a reflection argument to control modes left undetermined by local identities. Its spectral statement is for the invariant sector reconstructed from that law.
