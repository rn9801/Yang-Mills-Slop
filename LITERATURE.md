# A reading guide to the literature

[Collection](README.md) · [Guide to the arguments](docs/proof-guide.pdf) · [Planar models](2d/README.md) · [Three-dimensional models](3d/README.md) · [Pure gauge models](pure-gauge/README.md)

This guide gives a starting point for each mathematical question. The individual bibliographies give publication details and the papers identify the steps that use each reference. References to recent working manuscripts describe their arguments and scope. Their inclusion does not certify the results.

## Which gap does a lattice calculation measure?

[Wilson (1974)](https://doi.org/10.1103/PhysRevD.10.2445) introduced the loop observable for external colour sources. [Lüscher (1977)](https://doi.org/10.1007/BF01614090) and [Osterwalder and Seiler (1978)](https://doi.org/10.1016/0003-4916(78)90039-8) provide the transfer and reflection-positivity framework. A loop with a long temporal side probes propagation in the presence of sources. A vacuum mass gap requires a spectral estimate on the physical space without those sources.

For the Higgs problem, [Fradkin and Shenker (1979)](https://doi.org/10.1103/PhysRevD.19.3682) study the phase diagram with matter. [Fröhlich, Morchio and Strocchi (1981)](https://doi.org/10.1016/0550-3213(81)90448-X) explain the role of gauge-invariant composite fields in interpreting the spectrum. In the [3D papers](3d/README.md) the unresolved issue is the low-energy neutral sector when a nontrivial gauge group survives.

## How can a planar loop be computed?

[Driver (1989)](https://doi.org/10.1007/BF01218586), [Gross, King and Sengupta (1989)](https://doi.org/10.1016/0003-4916(89)90032-8) and [Lévy (2003)](https://doi.org/10.1090/memo/0790) relate the planar and surface theories to holonomies on graphs and paths. [Lévy’s planar master field](https://arxiv.org/abs/1112.2452) supplies the pure large-rank reference for the [polygon calculation](2d/large-n/polygons.tex).

The loop equation goes back to [Makeenko and Migdal (1979)](https://doi.org/10.1016/0370-2693(79)90131-X). See [Kazakov and Kostov (1980)](https://doi.org/10.1016/0550-3213(80)90072-3) for two dimensions and [Driver, Hall and Kemp (2017)](https://doi.org/10.1007/s00220-016-2793-6) for three proofs on the plane. [Shen, Smith and Zhu](https://arxiv.org/abs/2512.00570) study the lattice hierarchy with Higgs matter. The [continuum crossing argument](2d/large-n/crossing.tex) in this collection also has to control the Green function closing an open line as a small region is deformed.

## What changes when the scalar field fluctuates?

The sequence of papers by Brydges, Fröhlich and Seiler develops [general methods](https://doi.org/10.1016/0003-4916(79)90098-8), [lattice convergence](https://doi.org/10.1007/BF01197918) and the [two-dimensional Abelian Higgs model without cutoffs](https://doi.org/10.1007/BF01208500). [Chandra and Chevyrev (2024)](https://doi.org/10.1007/s00220-024-05008-4) study the gauge marginal in an Abelian Higgs model. [Sauzedde](https://arxiv.org/abs/2412.16781) connects a renormalized Brownian area to the Abelian theory. These comparisons help isolate the matrix transport and subtraction problems in the [fixed-rank](2d/planar/front.tex) and [large-rank](2d/large-n/introduction.tex) drafts.

In [*Construction of the 2D non-Abelian Yang–Mills–Higgs measure via stochastic quantisation*](https://arxiv.org/abs/2611.03640) (2026), Bjoern Bringmann, Sky Cao, Martin Hairer and Wenhao Zhao construct the measure on a two-dimensional torus at arbitrary fixed couplings. They use a gauge-covariant approximation to the Langevin stochastic partial differential equation (SPDE) to obtain bounds uniform in stochastic time. Irreducibility and the strong Feller property give uniqueness of the invariant law. The [fixed-rank draft](2d/planar/front.tex) takes the infinite-volume limit before removing the lattice cutoff. The [large-N draft](2d/large-n/introduction.tex) also studies the dependence of observables on rank. Neither draft assumes an identification with the stochastic construction.

[Chatterjee’s scaling limit](https://doi.org/10.2140/pmp.2026.7.339) provides a comparison for the [Gaussian note](2d/weak-coupling/weak-higgs.tex). For the different question of lattice dynamics, see [Shen, Zhu and Zhu (2026)](https://doi.org/10.1007/s00220-025-05528-7). For stochastic quantisation in three dimensions, see [Chandra, Chevyrev, Hairer and Shen (2024)](https://doi.org/10.1007/s00222-024-01264-2).

## Where do the estimates across scales enter?

Bałaban’s [averaging operations](https://doi.org/10.1007/BF01211042), [background-field analysis](https://doi.org/10.1007/BF01229381) and [large-field estimates](https://doi.org/10.1007/BF01238433) provide context for successive lattice integrations. For Higgs fields see [Bałaban, Imbrie and Jaffe (1985)](https://doi.org/10.1007/BF01206191). For continuum and infinite-volume limits in the Abelian model see King’s [first](https://doi.org/10.1007/BF01221651) and [second](https://doi.org/10.1007/BF01206942) papers.

Two recent working manuscripts provide more specific comparisons.

- [OpenAI, *Continuum Yang–Mills theory*](https://github.com/yang-mills-group/OpenAI-informal-20261115). Part I is the source of the block method adapted in [3D Paper I](3d/front.tex). A continuum construction alone does not give the infrared bound.
- [Alpöge–Sussman project, YM3 II](https://github.com/ethanwsussman/Yang--Mills-LLM-experiment/blob/3932084a9b82fc79466b4a2faad9ec032b637445/YM3/YM3_II.pdf). Section 18 provides the comparison for [doubling periodic directions](3d/sun_pressure.tex). The [sufficient ratio bound](3d/README.md#the-unresolved-estimate) for the residual gauge group still has to be established.

## How do the pure gauge arguments differ?

For the four-dimensional Abelian weak phase see [Guth (1980)](https://doi.org/10.1103/PhysRevD.21.2291) and [Fröhlich and Spencer (1982)](https://doi.org/10.1007/BF01213610). The [related U(N) spectral manuscript](https://github.com/rn9801/Gapless-U-N--Yang-Mills/blob/1bc397510f65544fb932a5480ff61bb316b71d97/U-N-4D-mass-gap-proof.pdf) uses a Fourier obstruction. The [two-slab note](docs/unitary-gaplessness.pdf) explains it in real space. The separate [determinant paper](docs/determinant-Wilson.pdf) uses oblique reflections, with precedent in [Evertz and collaborators (1987)](https://doi.org/10.1016/0370-2693(87)90542-9). Compare the [centre-neutral bound of Nissim](https://github.com/rn9801/Perimeter-law-lower-bound-for-center-neutral-Yang-Mills-theories/blob/761039e3179793740c887f16e8b42b4b1579ce6b/paper/main.pdf) for a different representation class.

For the strong phase, see [Shen, Zhu and Zhu (2023)](https://doi.org/10.1007/s00220-022-04609-1) and the area-law results of Cao, Nissim and Sheffield by [expanded parameter regimes](https://arxiv.org/abs/2505.16585) and [dynamics](https://arxiv.org/abs/2509.04688). The [two SU(N) drafts](pure-gauge/README.md#special-unitary-groups-and-the-order-of-limits) separate direct weak-coupling asymptotics from control at one fixed coupling through an unbounded number of scales.
