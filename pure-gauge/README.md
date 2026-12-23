# Pure lattice gauge theory

[Collection](../README.md) · [Guide to the arguments](../docs/proof-guide.pdf) · [Build and checks](../BUILDING.md) · [Original submissions](#source-history)

These four drafts concern the Wilson measure at fixed finite rank and fixed lattice spacing. In each paper the side of the spatial box can grow without removing the lattice cutoff. The four-dimensional U(N) papers exploit a continuous central phase. That argument has no counterpart for the determinant of an SU(N) matrix, which is identically one.

| Question | Start here | Main proof to examine |
| --- | --- | --- |
| Does a determinant charge obey an area or perimeter law? | [Determinant loops](../docs/determinant-Wilson.pdf) · [Source](determinant-Wilson.tex) | Theorem 1.1, §§3–5 and Appendices A–C |
| Can a local observable detect arbitrarily small positive energies? | [Two-slab test](../docs/unitary-gaplessness.pdf) · [Source](unitary-gaplessness.tex) | Proposition 1.1, then the compact-flux and transfer arguments in §2 |
| What follows directly as the bare coupling decreases? | [Bounds on growing scales](../docs/SU-N-weak-coupling-note.pdf) · [Source](SU-N-weak-coupling-note.tex) | Theorems 2.1 and 3.1. Proposition 1.2 has an additional hypothesis |
| Can one control all scales at a fixed weak coupling in $d\ge5$? | [Two phases of SU(N)](../docs/SU-N-phase-transitions.pdf) · [Source](SU-N-phase-transitions.tex) | Theorem 1.1, the iteration in Proposition 7.1 and its applications in §§8–12 |

The notation $P_p$ denotes the holonomy of one plaquette and the trace is unnormalized. The two pairs of papers use different parameters.

| Group | Single-plaquette weight up to a constant | Weak coupling |
| --- | --- | --- |
| U(N) | $`\exp(N\beta\,\mathrm{Re}\,\mathrm{Tr}\,P_p)`$ | $\beta\to\infty$ |
| SU(N) | $`\exp(t^{-2}\,\mathrm{Re}\,\mathrm{Tr}\,P_p)`$, with $\beta=N/t^2$ | $t\downarrow0$ |

## Four dimensions and the determinant

For a rectangle of area $A=RT$ and perimeter $P=2(R+T)$, let $W$ be the expectation of the determinant of its holonomy. The [loop paper](../docs/determinant-Wilson.pdf) proposes two estimates.

- At strong coupling, $400(1-e^{-2N^2\beta})<1$, the cost $-\log W$ is comparable to $A$ in every translation-invariant Wilson Gibbs state.
- At sufficiently weak coupling for the given rank, $P/(96\beta)\le-\log W\le C_N P/\beta$ in a chosen symmetric state. Appendix A first takes a thermodynamic limit with an auxiliary interaction and then removes it. The resulting state satisfies the pure Wilson conditional laws.

The proof spreads a pair of determinant charges across a spatial slice. The estimates to examine are the localization of the repaired spatial flow in §4, the separation-independent one-step bound in §5 and the diagonal and axial reflection arguments in Appendices A and B. The string tension concerns the determinant representation alone. The paper leaves the defining representation at higher rank and singularities of the thermodynamic pressure undecided.

### The short-loop identity

[Appendix C, Lemma C.1](unitary-trace-lemma.tex) incorporates the unpublished note *A trace identity for short loops in U(N)*. If $X_j$ are Hermitian, the identity has the form

```math
\prod_j e^{iX_j}=I,\qquad
\sum_j\lVert X_j\rVert_{\mathrm{op}}<2\pi
\quad\Longrightarrow\quad \sum_j\mathrm{Tr}\,X_j=0.
```

Following a unit vector along the loop rules out an eigenvalue at $-1$ and permits a continuous choice of phase. At equality a single complex line can complete a full turn. This gives a threshold independent of the rank. The appendix is included by the determinant paper’s main source.

### Spectral weight in periodic states

The [expository note](../docs/unitary-gaplessness.pdf) considers **any** local weak limit of growing even periodic cubes. The configuration of the two slabs in Figure 1 gives a real-space obstruction to summable correlations. Closedness forces one response to vanish under the summability hypothesis. A Ward identity forces the other to tend to $1/\beta$. The proof repairs integer currents and averages the logarithm cuts to recover these identities in the compact theory. It removes the entire invariant component before inferring low positive energies.

For every finite $N\ge1$ and $\beta\ge10^4$ the stated conclusion is that, for each choice of time direction, at least one component of $`\mathrm{Im}\,\mathrm{Tr}\,P_p`$ has spectral weight in every interval $(0,\varepsilon)$ of positive energy. This is the spectral statement of the related [research preprint](https://github.com/rn9801/Gapless-U-N--Yang-Mills/blob/1bc397510f65544fb932a5480ff61bb316b71d97/U-N-4D-mass-gap-proof.pdf), which uses a Fourier argument. The two-slab exposition and the determinant paper share the localization idea. A zero spectral threshold alone supplies no perimeter lower bound, and the two state constructions need not coincide.

## Special unitary groups and the order of limits

The [growing-scales note](../docs/SU-N-weak-coupling-note.pdf) starts with a periodic thermodynamic limit at each $t$. In $d\ge3$ the proposed direct bound is $m_{\mathrm{phys}}\le C_{d,N}t^{2/(d+3)}$. The Gaussian loop asymptotic has perimeter $o(t^{-1/6})$. In $d\ge4$ the two-sided perimeter estimates extend to arbitrarily long strips of width at most $t^{-1/6}$. In the lower bound for a general rectangle the term $t^{1/6}RT$ can dominate the perimeter at fixed $t$.

The static potential takes the long-time limit **first** at each fixed separation, then sends $t$ to zero. Uniformity over separation requires the further bounded-aspect-ratio input in §3.1. The fixed-coupling zero-gap criterion in Proposition 1.2 assumes uniform control of a family of block transformations.

The [phase draft](../docs/SU-N-phase-transitions.pdf) asks whether a **fixed, positive weak coupling** gives a zero gap and perimeter bounds at arbitrarily large distances in $d\ge5$. Theorem 1.1 proposes both conclusions in the unique translation-invariant Gibbs state at that coupling. The loop claim covers every fixed nontrivial irreducible representation, including those with trivial central character. The threshold can depend on the representation.

The main step to check is the [density iteration in Proposition 7.1](SU-N-phase-transitions.tex#L3098-L3119). Blocking by a factor $L$ reduces the leading curvature fluctuation by $L^{2-d/2}$. The estimates in §§5–7 have to control large fields and the quadratic response uniformly through arbitrarily many steps. The factor becomes one in $d=4$.

Two further predictions depend on the same iteration. [Section 13](SU-N-phase-transitions.tex#L4793-L4805) gives a limiting cost per unit perimeter for rectangles of arbitrary aspect ratio and a constant correction from the four corners for comparable sides. [Section 14](SU-N-phase-transitions.tex#L5363-L5374) predicts a strictly positive limit for the covariance of the local plaquette energy at separation $n$ multiplied by $n^{2d}$. Such a power law would itself exclude a positive physical gap.

The classical strong-coupling results in §2 provide the comparison for representations with nontrivial central character. The number, locations and order of the transitions remain open here.

## Source history

The [submission snapshot](https://github.com/rn9801/Yang-Mills-Workspace/tree/81e31a62d9cdfdf45c5f379384c7946d0a37bf07) retains all five supplied TeX/PDF pairs before editing. In that snapshot `U(N)-Gapless` is filed as `unitary-gaplessness`. The current edition integrates the short-loop note in Appendix C and builds four papers. The draft bylines remain blank.

Run `make pure` from the repository root to regenerate the four PDFs and `make check-pure` for [finite checks](checks.py) and [Gaussian blocking identities](check_block.py). The checks address specific normalizations and finite-dimensional identities. They cannot certify a thermodynamic limit, a uniform iteration or a phase transition.
