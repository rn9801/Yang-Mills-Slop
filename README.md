# Statement of Purpose
This repo contains a collection of AI generated papers relating to Yang-Mills Theory. The problems solved here are all based on research questions I was interested in solving pre-AI, and I wanted to see which ones could be solved in one shot by AI. The papers were generated with ChatGPT Astra 6.3 on Ultra/Persistent mode with each manuscripts taking roughly between 0.5 and 3 hours to generate with almost no human input. These papers are not yet lean formalized and I do not claim to have a detailed understanding of them as of December 23rd 2026.

# Yang–Mills theory and Higgs fields

[**Guide to the arguments**](docs/proof-guide.pdf) · [Two dimensions](2d/README.md) · [Three dimensions](3d/README.md) · [Pure lattice gauge theory](pure-gauge/README.md) · [Literature](LITERATURE.md) · [Build and verification](BUILDING.md)

This collection studies Wilson loops, Higgs-ended lines and the spectrum of gauge-invariant excitations. Five manuscripts concern a single fundamental Higgs field in two or three dimensions. Four study pure gauge theories at fixed lattice spacing. Each entry below links to a typeset paper and its LaTeX source.

> **Research status.** These are unsigned working manuscripts. The proofs await independent mathematical review. The full three-dimensional Higgs gap at higher rank remains open here. The four-dimensional gaplessness claim concerns the full U(N) theory at fixed lattice spacing. The proposed fixed-coupling SU(N) phase result requires at least five dimensions. This collection makes no claim to solve the four-dimensional continuum Yang–Mills mass-gap problem.

## With a fundamental Higgs field

| Read the paper | Model and scope | Status | Source |
| --- | --- | --- | --- |
| [An interacting planar scaling limit](docs/planar-higgs.pdf) | 2D SU(N) at fixed rank and large subtraction mass. A joint law for gauge transports and a distribution-valued Higgs field, with a gap for the invariant observables. | Proposed proof | [LaTeX](2d/planar/main.tex) |
| [Wilson loops and Higgs lines at large N](docs/planar-large-n.pdf) | 2D SU(N). Deterministic limits for normalized loops, endpoint-smeared lines and the smeared Wick square. Brownian bridge formula and Makeenko–Migdal equations. | Proposed proof | [LaTeX](2d/large-n/main.tex) |
| [Continuum limits and the SU(2) mass gap](docs/three-dimensional-higgs.pdf) | 3D Paper I. Renormalized density and current correlations in the deep Higgs regime. A volume-first limit and gap for SU(2), with subsequential full-space limits at higher rank. | Proposed proof | [LaTeX](3d/main.tex) |
| [The higher-rank mass gap problem](docs/higher-rank-mass-gap.pdf) | 3D Paper II. A larger Hilbert space with charged probes and residual loops. Sector bounds, low-energy weight in the ordinary density and criteria for a vacuum gap. | Work in progress | [LaTeX](3d/progress.tex) |
| [Gaussian scaling at weak coupling](docs/weak-higgs.pdf) | 2D SU(N) and U(N) as both couplings vanish. A Gaussian law for the radial fluctuation, massive vectors and residual curvature, with a gap in the invariant sector. | Archived note | [LaTeX](2d/weak-coupling/weak-higgs.tex) |

**For a first calculation**, start with the [large-N examples and loop calculator](2d/large-n/README.md). A simple loop enclosing area $A$ has limiting normalized trace $e^{-\alpha A/2}$. Traversing it twice gives $(1-\alpha A)e^{-\alpha A}$. For an open path, the scalar fields at its ends bring in a renormalized return bridge. The [two-dimensional guide](2d/README.md) compares the three parameter conventions and orders of limits.

**For the gap problem**, read Paper I before Paper II. Keep [both PDFs](docs/) in the same directory to follow cross-paper links in a compatible PDF reader. One fundamental vector leaves an SU(N−1) gauge group at higher rank. The [three-dimensional guide](3d/README.md) identifies the [missing infrared estimate](3d/README.md#the-unresolved-estimate), the arguments that depend on it and the [fixed-spacing supplement](3d/residual-lattice.md).

## Pure lattice gauge theory

| Read the paper | Model and scope | Status | Source |
| --- | --- | --- | --- |
| [Area and perimeter laws for determinant Wilson loops](docs/determinant-Wilson.pdf) | 4D U(N). Rectangular loops at fixed rank. The weak-coupling bound uses a specially constructed symmetric Gibbs state. | Proposed proof | [LaTeX](pure-gauge/determinant-Wilson.tex) |
| [A two-slab test for gaplessness](docs/unitary-gaplessness.pdf) | 4D U(N). A Maxwell calculation and a geometric argument for low positive energies in periodic Wilson limits. | Expository note | [LaTeX](pure-gauge/unitary-gaplessness.tex) |
| [Weak-coupling bounds on growing scales](docs/SU-N-weak-coupling-note.pdf) | SU(N) in $d\ge3$. A gap upper bound, rectangular loops and the static potential at fixed separation. | Direct and conditional results | [LaTeX](pure-gauge/SU-N-weak-coupling-note.tex) |
| [Two phases of pure SU(N) lattice gauge theory](docs/SU-N-phase-transitions.pdf) | $d\ge5$. A proposed gapless phase at fixed weak coupling, with two-sided perimeter bounds for rectangular Wilson loops in each fixed nontrivial irreducible representation. | Proposed proof under review | [LaTeX](pure-gauge/SU-N-phase-transitions.tex) |

**The proposed weak phase of SU(N).** The [phase paper](docs/SU-N-phase-transitions.pdf) holds the bare coupling at a sufficiently small positive value while distances grow without bound. It predicts a unique translation-invariant Gibbs state, a positive perimeter coefficient independent of the rectangle’s aspect ratio and a plaquette energy covariance decaying as $n^{-2d}$ at separation $n$. The key step awaiting review is [Proposition 7.1](pure-gauge/SU-N-phase-transitions.tex#L3098-L3119). Its bounds must hold through arbitrarily many changes of scale. Each step reduces the leading curvature fluctuation by a factor $L^{2-d/2}$ for block size $L>1$. This gain disappears in four dimensions.

The [pure-gauge guide](pure-gauge/README.md) compares this claim with the bounds on growing scales and explains the states, normalizations and observables in all four papers.

The unpublished note *A trace identity for short loops in U(N)* is incorporated as **Appendix C** of the [determinant paper](docs/determinant-Wilson.pdf). Its [proof and sharpness example](pure-gauge/unitary-trace-lemma.tex) are used in the discussion of compact fluxes.

## Reading and reproducing the work

- The [PDF guide](docs/proof-guide.pdf) traces the arguments from the main statements to the estimates that need scrutiny. Its [source](guide/main.tex) imports numbered references when the collection builds.
- [Build instructions](BUILDING.md) give the dependencies, individual targets and scope of the finite checks. Run `make` to build all papers and the guide, `make check-papers` to check documents and links, and `make check` for mathematical diagnostics.
- The [literature guide](LITERATURE.md) identifies the main sources for each question. Each paper contains its own bibliography. For a reproducible citation, give the manuscript title, its research status, the section or theorem number and the Git commit of the version used. The [source history](pure-gauge/README.md#source-history) preserves the original submitted files.

Corrections are most useful when they identify the paper and version, the precise estimate or passage, and which conclusions would be affected.
