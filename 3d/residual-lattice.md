# The residual gauge group for one fundamental Higgs field in three dimensions

**Supplement to the [three-dimensional manuscripts](README.md) · Fixed lattice spacing · Research draft**

## Main result at fixed spacing

Integrating out the Higgs radius gives an exact positive marginal on compact SU(N) links with local SU(N−1) symmetry. The radial integral contributes the factor $Z(t)/Z(0)$ to the Wilson weight. Under the radial comparison hypothesis $\delta>0$, the block inequality $\Gamma_R(m)<1$ in (5) at an admissible positive rate $m$ gives a transfer gap of at least $m$ in lattice units. This holds at sufficiently strong coupling by (12). A rate bounded below in physical units along the proposed continuum trajectory remains open.

## Introduction

A nonzero fundamental vector of $SU(N)$ has stabilizer $SU(N-1)$. For $N=2$ the vector fixes the entire gauge frame. For $N>2$ it leaves a gauge field which can carry fluctuations on scales far beyond the correlation length of the Higgs radius. Can one isolate the remaining infrared problem in a model with only compact variables, while retaining the effect of the fluctuating radius?

This note gives such a reduction at each cutoff. The fixed-length gauge–Higgs phase diagram of [Fradkin and Shenker](#references) provides context for the symmetry question. Here the length is unbounded and its conditional distribution depends on the links. Analyticity along a path in bare parameters would by itself give no uniform physical lower bound on a transfer gap.

### Results and proof strategy

* **Conditional radial estimates.** A change of gauge isolates the radius at each site. A uniform lower bound for its one-site curvature gives a quantile coupling. Iteration bounds the response to altered links by a massive lattice Green function. Equations (1)–(4) give the comparison and the locality of the resulting effective link weight.
* **A sufficient gap test.** Equation (5) bounds the expected number of new disagreements after a block is resampled. The argument uses finite-size comparison in the sense of [Dobrushin and Shlosman](#references) and the block comparison perspective of [Rebeschini and van Handel](#references). Equations (6)–(10) give the error estimates and the contraction proof for the present specifications. Reflection positivity transfers decay to a spectral bound. Achieving the physical rate in (11) along the cutoff sequence remains open.
* **Two regimes at fixed spacing.** Equation (12) verifies the test at strong coupling. At large bare radius, (13) identifies the residual Wilson law in finite volume. The estimates (14)–(16) control selected symmetry sectors and show how a strict comparison bound for the pure residual model survives integration of the heavy variables. The stability statement assumes that bound.

The [full higher-rank vacuum gap](README.md#the-unresolved-estimate) remains open. The strong-coupling estimate, the large-bare-radius limit and the proposed continuum trajectory use different parameter ranges.

### Relation to continuum constructions

[Paper I](../docs/three-dimensional-higgs.pdf) fixes the ultraviolet tuning. [Paper II](../docs/higher-rank-mass-gap.pdf) studies residual gauge modes and gives further conditional criteria. In particular its [one-scale comparison](sun_terminal.tex) concerns a positive finite-range reference law at a physical mesh. The block test (5) below instead uses the exact compact marginal at the original spacing.

For a continuum comparison, [Bringmann, Cao, Hairer and Zhao](#references) construct the non-Abelian Yang–Mills–Higgs measure on a two-dimensional torus by stochastic quantisation. Their invariant law concerns evolution in an auxiliary time. The gap test below concerns translations along a coordinate of the three-dimensional lattice.

The proposed pure-gauge constructions operate in different settings. OpenAI’s [four-dimensional manuscript](https://github.com/yang-mills-group/OpenAI-informal-20261115) addresses the continuum limit and leaves the mass gap open. The Alpöge–Sussman [three-dimensional working manuscript](https://github.com/ethanwsussman/Yang--Mills-LLM-experiment/blob/3932084a9b82fc79466b4a2faad9ec032b637445/YM3/YM3_II.pdf) retains a fixed-physical-side box hypothesis for confinement. Its Theorem AS(9) concerns a small twisted section. The fixed-spacing estimates below do not assume either continuum construction.

## Exact splitting and the relevant scales

Take $N\ge 2$, $`e=e_N`$, $`H=\{k\in SU(N):ke=e\}=SU(N-1)`$. Write $\tau$ for the real bare squared-radius parameter, which may include the mass subtraction. At one positive lattice spacing the weight is

```math
 \exp\!\left\{
 \frac{b_N}{g^2}\sum_p\operatorname{ReTr} U_p
 -\frac1{2g^2}\sum_{xy}|U_{xy}h_y-h_x|^2
 -\frac{\lambda}{g^2}\sum_x (|h_x|^2-\tau)^2
 \right\}
```

up to constants, with $`b_N>0`$ fixed by the normalization. With the trace metric of the companion manuscript $`b_N=1/2`$. We use an even torus of side at least four and $d=3$. The variables $`s_x=|h_x|`$ have radial measure $`s_x^{2N-1}ds_x`$. Choose a Borel section of $SU(N)\to S^{2N-1}$ and make the gauge transformation to $`h_x=s_x e`$. Haar invariance conditional on the directions proves the measure identity and the directions integrate out of gauge-invariant observables. All scalar zero sets are null. Put

```math
 t_{xy}=\operatorname{Re}(e^\dagger U_{xy}e),\qquad
 |D_{xy}h|^2=(s_x-s_y)^2+s_xs_y |(U_{xy}-I)e|^2
             =s_x^2+s_y^2-2t_{xy}s_xs_y .
```

The transformed link law retains an independent $H$-gauge symmetry at every site. In the chart $U=\exp(B)V$ near $H$, $B\in\mathfrak h^\perp,\ V\in H$, the broken part has real dimension $2N-1$. The link quadratic form at radius $r$ is $`r^2\|B e\|^2`$. Its kernel in the full link algebra has dimension $N(N-2)$ per link. There is no such kernel for $SU(2)$.

A residual link $\exp A$ in $H$ costs curvature only. Even the exact good configuration $`s_x=r,\ U_{xy}=V_{xy}\in H`$ can have every $`t_{xy}=1`$ and every plaquette trivial while the residual holonomy around a torus cycle is arbitrary. More substantially, in a local frame the transverse curvature Hessian has a $|p|^2$ zero at small momentum. No single-valued local gauge fixing that removes only longitudinal directions gives it a positive transverse lower bound. For a translation-invariant exponentially local analytic action stationary at this vacuum, residual gauge invariance gives

```math
 \widehat M(p)\,(q(p)\otimes X)=0,\qquad
 q_i(p)=e^{ip_i}-1,\quad X\in\mathfrak h .
```

Here $M$ can include the mixed Hessian rows for every other field. Differentiating at $p=0$ gives vanishing on every constant residual link direction. In particular neither analytic loop terms nor a local Schur complement with an invertible massive block can supply the missing constant transverse term. This argument does not exclude a mass for gauge-invariant states. It identifies why the massive Gaussian proof cannot yield it.

In the units of the companion manuscript $`g_n^2=a_n g_*^2,\ r_n=a_n r_*`$, and completion of the square gives $`\tau_n=r_n^2-g_n^2(c_{1,n}+g_n^2c_{2,n})/(2\lambda)`$. A bounded $`c_{1,n}`$ and linearly growing $`c_{2,n}`$ give $`|\tau_n|=O(g_n^2)`$ as $n\to\infty$. The arguments below need only the displayed quantitative hypotheses at each cutoff. After any perturbative decimation stopping at $`g_*\ll1`$, the residual Wilson coefficient still has order $`1/g_*^2`$. Power-counting to a side $R$ gives effective coupling squared $`R g_*^2`$. The physical expectation for a residual mass is of order $`g_*^2`$ in these terminal units. The crossover $`R\asymp g_*^{-2}`$ already lies outside the perturbative control. The estimate of order $`r_*`$ for a completely broken group has no automatic extension even as a conjectural leading asymptotic to the full $SU(N)$ vacuum for large $`r_*/g_*^2`$.

## Elimination of the unbounded field on the fine lattices

For fixed links the conditional law of the radii is

```math
\begin{aligned}
 \nu_t(ds)&=Z(t)^{-1}\exp\!\left\{-\sum_x W(s_x)+
 g^{-2}\sum_{xy} t_{xy}s_xs_y\right\}\prod_x\mathbf1_{s_x>0}\,ds_x,\\ W(s)&=g^{-2}[\lambda(s^2-\tau)^2+d s^2]-(2N-1)\log s .
\end{aligned}
```

Treat the $t$'s as arbitrary numbers in $[-1,1]$, including the value 0 which disconnects a bond. The same convention applies to finite subgraphs with cut bonds. Write

```math
 \delta=2g\sqrt{12\lambda(2N-1)}-4\lambda\tau,\quad
 b=2d+\delta,\quad
 Q=\frac{\tau+\sqrt{\tau^2+2Ng^2/\lambda}}2.
```

Assume $\delta>0$. This holds on every sufficiently fine lattice when $`\tau_n=O(g_n^2)`$. It also holds for large $g$ at fixed $\lambda,\tau$. All bounds below are uniform in the links, size of the torus and boundary cuts. The rate need not be uniform in native lattice units.

### Conditional comparison

Let $A$ be nearest-neighbour adjacency, $G=(bI-A)^{-1}$. For $0<\theta<\operatorname{arcosh}(1+\delta/(2d))$,

```math
 \sup_x\sum_z G_{xz}e^{\theta |x-z|_1}
 \le S_\theta:=\frac{2^d}{b-2d\cosh\theta}.
 \tag{1}
```

Use periodic shortest distance on tori. Indeed expand $G$ in nonnegative paths, lift each path to the integer lattice, majorize the exponential by the sum over the $2^d$ choices of signs of the displacement and sum the geometric series. At $\theta=0$ one can take $`S_0=1/\delta`$. Cutting edges only decreases the path sums.

There is a coupling of $`\nu_t,\nu_{t'}`$ with

```math
 \|s_x-s'_x\|_2\le \sqrt Q\sum_zG_{xz}\sum_{w\sim z}|t_{zw}-t'_{zw}|.
 \tag{2}
```

First, $`\sup_x E_{\nu_t}s_x^2\le Q`$. At a maximizing site write $`M=E s_x^2`$, integrate the derivative of $`s_x`$ times the density and use Cauchy–Schwarz. This gives

```math
 2Ng^2=4\lambda E(s_x^4-\tau s_x^2)
       +2d M-\sum_{y\sim x}t_{xy} E(s_xs_y)
 \ge 4\lambda(M^2-\tau M).
```

Higher moments are uniformly bounded at fixed $g,\tau$ by the same integration with $`s_x^{p-1}`$ for $p\ge2$, using Hölder at a site maximizing $`E s_x^p`$.

For the single-site conditional with tilt $`h=\sum_{y\sim x}t_{xy}s_y`$, the density is proportional to $\exp(-W(s)+h s/g^2)$. By AM–GM,

```math
 g^2 W''(s)=2d-4\lambda\tau+12\lambda s^2+
                   g^2(2N-1)/s^2\ \ge b .
```

The quantile $`u\mapsto q_h(u)`$ is monotone in $h$ by likelihood-ratio ordering. For $h'>h$ and $c=(h'-h)/b$, compare the density at $h'$ to the density at $h$ shifted right by $c$. On $(c,\infty)$ the log-ratio has derivative at most zero. The shifted law gives zero mass to $(0,c]$, so the difference of the densities can only change sign from positive to negative. Hence $`0\le q_{h'}-q_h\le c`$ pointwise.

Start the two laws independently at stationarity. Visit every site cyclically, coupling each update by the same uniform quantile. The vector $`u_x=\|s_x-s'_x\|_2`$ after an update at $x$ satisfies

```math
 u_x^{\rm new}\le b^{-1}\big[(Au)_x+\sqrt Q
                         \sum_{y\sim x}|t_{xy}-t'_{xy}|\big].
```

The right side of (2) solves the equality for simultaneous updates. Each complete cyclic sweep contracts the positive error above that solution in sup norm by at least the factor $2d/b<1$. Take a subsequential coupling limit by tightness of the fixed marginals and lower semicontinuity of squared distance. This proves (2). The same proof works when pinning a set $D$ of radial coordinates to two different boundary samples at fixed $t$. On the complement use the restricted adjacency and an inhomogeneous term $`\sum_{y\sim x,\ y\in D}\|s_y-s'_y\|_2`$. If the two boundary samples are independent with the correct marginal, that term is at most $2\sqrt Q$ per incident boundary bond. After conditioning on both samples each sweep preserves the two correct conditional marginals.

### Conditional covariance and the compact marginal

First, for bounded functions $F,J$ Lipschitz in the radial coordinates on finite supports $D,E$ with constants bounded uniformly in the links, there is a cutoff-dependent constant such that

```math
 \sup_t |\operatorname{Cov}_{\nu_t}(F,J)|
 \le C_{F,J,g,\theta} e^{-\theta d(D,E)}.
 \tag{3}
```

For disjoint supports condition on $`s_D`$, take an independent boundary copy, subtract the second conditional expectation of $J$, and apply the pinned estimate. For intersecting supports enlarge the constant. This uses the $\ell^1$ Lipschitz norm and the path estimate (1). Uniformly in volume the conditional expectation $`\bar F(U)=E_{\nu_t}F(U,s)`$ is approximable to sup error $`C_{F,g,\theta}e^{-\theta k}`$ by a bounded function reading links at distance at most $k+1$ from $D$, by setting all other $t$'s to zero in (2).

Second, the exact compact link marginal has density proportional to

```math
 \exp\!\left\{ \frac{b_N}{g^2}\sum_p \operatorname{ReTr}U_p
                    +\log Z(t)-\log Z(0)\right\}.
```

It is positive everywhere. Its radial log-weight score on a bond $e=xy$ is

```math
 L_e(t)=\partial_{t_e}\log Z(t)=g^{-2}E_{\nu_t}s_xs_y .
```

Consequently $`0\le L_e\le Q/g^2`$ and

```math
 |L_e(t)-L_e(t')|\le
 \frac{Q}{g^2}\sum_f\sum_{x\in e,\ z\in f}G_{xz}\,|t_f-t'_f| .
 \tag{4}
```

Here the site variable $x$ is summed over the two endpoints of $e$, and similarly for $z$. The identity

```math
 \log Z(t)-\log Z(0)=\sum_e t_e\int_0^1 L_e(\alpha t)\,d\alpha
```

and truncation of each summand outside successively larger balls give a uniformly absolutely summable interaction for the compact links with any exponent below $\theta$ when measured by the ball radius. To compare volumes, cut all bonds outside the common ball before evaluating $`L_e`$. The disconnected part cancels. The truncation error is bounded by (1) and (4), and the remaining integral is identical on any graph containing that ball. A conditional specification on a finite link block can be computed even more directly. Set all $`t_e`$ in the block to zero and interpolate only those bonds from zero to their actual values. Outside-only radial constants cancel. Thus every conditional weight is accessible by finite integrals with a uniform truncation error.

When $`\tau_n=O(g_n^2)`$, $`\delta_n\asymp g_n,\ Q_n=O(g_n)`$ and one may take $`\theta_n\asymp \sqrt{g_n}`$. This radial conditional rate exceeds the desired physical scale $`a_n`$ by a factor tending to infinity. Any infrared problem at longer scales can enter through the compact link marginal. The unconditional density can still inherit long-range correlations from the links.

## A box inequality on compact links only

The following sufficient criterion involves conditional partition functions in finite boxes and a controlled exponentially small tail. Its definition is independent of any candidate infinite-volume state. A massive theory may fail the criterion for a particular metric or choice of block.

Use positive links $i=(x,l)$ indexed by anchor $x$ and direction $l$. Write $d(i,j)$ for the $\ell^1$ distance of their anchors and use the same convention for sets. Take $`B_z`$ to contain all links anchored in $`z+\{0,\ldots,R-1\}^d`$. Each link belongs to $V=R^d$ translates. Let $`\gamma_z^\eta`$ be the compact link conditional in $`B_z`$ at exterior $\eta$, using (4) for the radial term. For $`j\notin B_z`$ and $0\le m<\theta$, let

```math
 C_{zj}(m)=\sup_{\eta,\eta'\ {\rm equal\ off}\ j}
    \inf_{\pi\in\Pi(\gamma_z^\eta,\gamma_z^{\eta'})}
    E_\pi\sum_{i\in B_z}e^{m d(i,j)}\mathbf1_{U_i\ne U_i'} .
```

Require the strict inequality

```math
 \boxed{\quad \Gamma_R(m)=\frac1V\sup_j\sum_{z:j\notin B_z}C_{zj}(m)<1.\quad}
 \tag{5}
```

All quantities can be defined in the infinite lattice using the convergent conditional weights. The supremum over $j$ then reduces to $d$ orientations at the origin.

### Tail and stability of (5)

If $j$ shares no plaquette with the block, (4) bounds the difference between the two unnormalized conditional log-weights, with irrelevant constants removed, by

```math
 D_{zj}=\frac{2Q}{g^2}
             \sum_{e\in B_z}\sum_{x\in e,\ y\in j}G_{xy}.
 \tag{6}
```

Indeed interpolate the $t$'s in $`B_z`$ from zero at each exterior, and use $`|t_j-t'_j|\le2`$. When shared plaquettes exist add $`2b_NN/g^2`$ for each such plaquette. Interpolating normalized densities along the segment of log-weights bounds total variation by $`D_{zj}`$, because the derivative of the density is the centered log-weight difference times the current density. A maximal coupling of the entire block gives

```math
 C_{zj}(m)\le D_{zj}\sum_{i\in B_z} e^{m d(i,j)} .
 \tag{7}
```

The large-distance sum is bounded using (1). For example when $`d(B_z,j)>T>2`$, $d(i,j)\le d(x,y)+dR+2$ for $`i\in B_z,\ x\in e,\ e\in B_z,\ y\in j`$, and $d(x,y)>T-2$. Thus the tail of $`\Gamma_R`$ is at most

```math
 \frac{8d^2 VQ}{g^2}\,e^{m(dR+2)-(\theta-m)(T-2)} S_\theta .
 \tag{8}
```

Here $`|B_z|=dV`$, each $e$ is counted in $V$ translates and each endpoint in $2d$ bonds. This also bounds the tail on any large torus. For the remaining $z$'s the same cut-bond truncation around $`B_z`$ changes log-weights uniformly by a quantity tending to zero, independently of the exterior. Total variation bounds and the triangle inequality for weighted Hamming transport imply that the infinite-lattice numbers $`C_{zj}`$ are limits of the torus numbers for each fixed displacement. Every finite assignment of the kept exterior links extends on both graphs. Therefore (5) holds with a common strict margin on all sufficiently large tori.

For fixed numerical parameters a strict upper bound below 1 is certifiable in principle by finite steps. Truncate (8), truncate the score computations, truncate the radial integrals using their quartic tail and approximate the remaining continuous weights uniformly on compact sets. Integrals in the radial denominators have explicit positive lower bounds from restricting the remaining variables to intervals such as $[1,2]$. The compact exterior is covered by a finite mesh with certified uniform moduli of continuity. Partition each interior group into cells of diameter $\epsilon$ and approximate the two conditional densities by functions constant on product cells. The total variation errors tend uniformly to zero. For these densities a finite transportation linear program with the same weighted Hamming cost on the cell indices gives the exact transport optimum. Couple the coordinates by identical Haar samples conditional on the cell whenever the two cell indices agree, and independently otherwise. Projection to cell indices gives the reverse bound. This resolves the equality discontinuity of the Hamming cost. The criterion can be computationally expensive. A certificate at a single bare lattice spacing has no automatic implication for finer lattices.

### Coupled block resampling

Let $`w_i>0`$ satisfy $`w_i\le w_j e^{m d(i,j)}`$, and let $`W_w`$ denote the minimum expectation of $`\sum_i w_i\mathbf1_{U_i\ne U_i'}`$ between two measures, initially in finite volume. Start at a minimizing coupling. For one update of block $`B_z`$ in both copies, the weighted discrepancy removed there is $`\sum_{i\in B_z} w_i p_i`$, where $`p_i=\Pr(U_i\ne U'_i)`$. If both updates use the same specification, the added discrepancy is bounded in expectation by

```math
 \sum_{j\notin B_z} C_{zj}(m) w_j p_j .
 \tag{9}
```

To see this, change discrepant exterior coordinates one by one and use the triangle inequality of the common $w$-weighted Hamming transport cost. Each one-coordinate change costs at most $`w_j C_{zj}`$. Optimal couplings exist by lower semicontinuity and compactness. Measurable choices to arbitrary precision also follow from the finite product-cell approximation above, choosing among finitely many linear-program bases and then correcting the marginal errors by maximal couplings.

Let $\mu$ be the compact link Gibbs law and $\mu'$ its tilt by a bounded nonnegative function of links on support $D$ with positive expectation. Both laws are preserved by using their own block conditionals. Outside $D$ the conditionals agree as specifications. For $`B_z`$ meeting $D$, add the trivial upper bound $`\sum_{i\in B_z} w_i`$ to (9), which suffices even for a zero-set constraint. By optimality, for each $z$ the removed discrepancy is at most the added one. Sum over $z$, take $`w_i=e^{m d(i,D)}`$ and use (5) with the torus margin. This gives

```math
 V(1-\Gamma_R^{\rm torus}(m)) W_w(\mu,\mu')
 \le \sum_{z:B_z\cap D\ne\varnothing}\sum_{i\in B_z} w_i
 \le d V^2 |D|e^{mdR}.
```

For bounded $`F_D,J_E`$, apply this estimate to the nonnegative parts of the real and imaginary parts of $`F_D`$. Changes of $`J_E`$ are bounded by $`2\|J_E\|_\infty`$ times the indicator of a discrepancy in $E$. It follows, with a fixed numerical constant, that

```math
 |\operatorname{Cov}_\mu(F_D,J_E)|
 \le \frac{C d V |D|e^{mdR}}{1-\Gamma_R^{\rm torus}(m)}
         \|F_D\|_\infty \|J_E\|_\infty e^{-m d(D,E)} .
 \tag{10}
```


The infinite-volume compact specification is continuous by uniform score truncation. Periodic subsequential limits obey its conditional identities by the same approximation. For uniqueness, compare two Gibbs measures with $`w_i=e^{-m d(i,0)}`$ for $m>0$. The total weight is finite and optimal couplings exist by compactness and lower semicontinuity in product topology. The infinite exterior version of (9) follows by finite changes and uniform total variation continuity for each block. The sum over $z$ is absolutely bounded by $`V(1+\Gamma_R(m))\sum_i w_i`$. There is no tilt, so the summed comparison gives $`W_w=0`$. If (5) holds at $m=0$, continuity in $m$ by (8) allows choosing a strictly positive $m$. This proves convergence of the periodic compact link laws.

### Lifting to the physical lattice sector

For bounded local gauge-invariant tests Lipschitz in $s$ uniformly in the links, use total covariance. The fixed-link covariance obeys (3). For the covariance of the two conditional means, expand each in increments of its approximants of radii $k=0,1,\dots$ from (2). Each increment has sup norm bounded by $`C_F e^{-\theta k}`$ and support of size at most $`C_F(1+k)^d`$. Apply (10) to each pair of increments and sum. Indeed, for original separation $D$, the new separation is at least $D-k-l-C$, and $\theta>m$. Thus the full correlation obeys $`C_{F,J,g}e^{-mD}`$ with the same exponent $m$. For local continuous tests with the stated bounded radial Lipschitz property the conditional approximants are continuous on the compact links. Consequently their expectations converge, giving the original local weak limit on the gauge-invariant algebra. For arbitrary bounded continuous tests one can first average over the on-site gauge groups and then approximate on compact sets using the uniform scalar moments. The gauge averages recover the full local law.

For the zero-source Wilson–Higgs action, the site and link reflection argument of [Osterwalder and Seiler](#references) gives the positive transfer contraction $T$. A dense family of states is generated by bounded compactly supported Lipschitz cylinder tests followed by gauge averaging. In unitary coordinates these are still uniformly Lipschitz in the radial variables. For each centered such state the spectral measure of $T$ has moments $`O_F(e^{-m k})`$ at separation $k$ in native units by the preceding estimate. Positivity implies support in $[0,e^{-m}]$. Density extends the spectral bound to the full lattice vacuum complement. The cutoff-dependent constants in (10) are harmless in this step.

In particular **a sufficient remaining infrared condition** at physical coupling fixed is that some $c>0$ and integers $`R_n<\infty`$ obey

```math
 \Gamma_{R_n}^{(n)}(c a_n)<1
 \qquad\text{for every sufficiently large } n .
 \tag{11}
```

No common margin in (11) is needed. The required $`c a_n<\theta_n`$ is automatic under the usual tuning above. If a reflection-positive continuum hierarchy is separately obtained as a limit of lattice observables in the corresponding positive-time spaces, the lattice spectral bound on centered vectors passes to the limiting vacuum sector by convergence of centered norms and translated inner products, taking $`k_n a_n\to t`$. This last implication requires the indicated convergence, for example along the lattice translations used in reconstruction. The box criterion itself contains no ultraviolet renormalization or non-Gaussianity assertion.

## Two unconditional checks

### A strong-coupling region with a fluctuating radius

Set $R=1$, so every block contains all $d$ links anchored at one site. At $m=0$, (6)–(7) and the exact row sum $1/\delta$ yield

```math
 \Gamma_1(0)\le
 \frac{d}{g^2}
 \left(12(d-1)b_N N+\frac{8dQ}{\delta}\right).
 \tag{12}
```

There are $2(d-1)$ plaquettes incident to a given exterior link and at most three other anchors counted per plaquette. In the radial sum each endpoint occurs in $2d$ bonds. Whenever $\delta>0$ and the right side is $<1$, this proves exponential clustering and a nonzero vacuum gap on the infinite lattice. At fixed $\lambda>0,\tau\in\mathbb R$ it applies for all sufficiently large $g$, since $Q=O(g)$, $\delta\asymp g$. In contrast, the explicit bound diverges along the weak-cutoff sequence. It gives no answer to (11).

### Exact decoupling at large bare radius, fixed spacing

Fix $g,\lambda>0$, a finite lattice and $\tau=R^2$, now with $R\to\infty$. For a link in a tubular neighborhood of $H$ use $U=\exp(B)V$ as above. The chart is two-sided $H$-equivariant with $V$ transforming as a residual link. Haar measure has a smooth density $`J(B)dB\,dV`$ there, with $J(0)>0$. Outside a fixed tube, $|(U-I)e|$ has a strictly positive minimum. Inside, after shrinking the tube, $`|(\exp(B)-I)e|\ge c\|B\|`$ because $B\mapsto Be$ is injective on $\mathfrak h^\perp$. Write

```math
 s_x=R+\frac{g}{R}u_x,\qquad B_e=\frac{g}{R}b_e .
```

For $`s_x\ge R/2`$ and all links in the tube the Jacobian factors after common scaling are bounded by fixed polynomials in the $`u_x`$'s and constants on $B$. The potential controls $`\lambda\sum u_x^2`$ and the link terms control $`c\sum\|b_e\|^2`$. Configurations with a radius below $R/2$ cost $\exp(-cR^4/g^2)$ up to a fixed-volume polynomial by the potential. With all radii at least $R/2$, any link outside the tube costs $\exp(-cR^2/g^2)$ up to such a polynomial. The Wilson factor is bounded uniformly in $R$ at fixed volume. Dominated convergence after common scaling now gives the limiting density proportional to

```math
 \exp\!\left\{\frac{b_N}{g^2}\sum_p\operatorname{ReTr}_{N-1}V_p
        -4\lambda\sum_x u_x^2-\frac12\sum_e\|b_e e_N\|^2\right\}
         \prod_e dV_e\,db_e\prod_x du_x.
 \tag{13}
```

The radial gradient tends to zero and the extra trace of 1 per plaquette is constant. In $`\|b_e e_N\|`$, $e$ indexes the bond while $`e_N`$ is the last basis vector.

Every bounded continuous residual gauge-invariant link test has a local lift by applying it to $V$'s and multiplying by invariant cutoffs supported in the tube and equal to 1 near $H$. Extend by zero and express this in scalar unitary frames. A change of local section is an $H$-transformation so the lift is gauge invariant and uniformly bounded. Hence estimates on these lifted tests that hold on finite tori uniformly as $R\to\infty$ transfer by (13) to pure $SU(N-1)$ Wilson tests. In particular an argument proving such uniform finite-volume exponential estimates would solve the matching pure-gauge problem at the corresponding coefficients. This is a precise test of a possible proof strategy. At fixed physical $M$, the bare $`\tau_n`$ tends to zero. Equation (13) by itself makes no assertion about the simultaneous continuum limit, the commutation of those limits, or a logical equivalence of the two gap problems.

## Stronger large-bare-radius statements at fixed spacing

The following estimates isolate symmetry sectors whose conditional means vanish for each configuration of the residual links. They apply to the same quartic potential and a single fluctuating fundamental field. Here $R=\sqrt{\tau}$ is the **bare** radius in native lattice units. In particular $R\gg1$ is outside the fine-cutoff regime of fixed physical parameters.

### Uniform charged-sector estimate for arbitrary residual links

For each fixed $`N,\lambda,b_N`$ there is $`R_0`$ so that for $`R\ge R_0`$ and $0<g\le1$, bounded gauge-invariant local tests of nonzero global scalar phase charge have exponentially decaying two-point functions on every torus and in every periodic subsequential limit. The decay rate can be taken $c\log R$ in native units. For $N=3$ the same holds for charge-conjugation-odd gauge-invariant local tests, in particular the imaginary nearest-neighbour Higgs current. The transfer gap conclusion concerns the indicated symmetry subspaces. It gives no bound on neutral, even excitations such as the scalar density.

To prove this, disintegrate each link exactly as

```math
 z_e=U_e e_N\in S^{2N-1},\qquad U_e=D(z_e)\widetilde V_e,\quad
 \widetilde V_e=\operatorname{diag}(V_e,1),\qquad V_e\in H.
```

The product reference is uniform sphere times probability Haar on $H$. Here $`D(z)e_N=z`$. Near $`e_N`$ use the smooth local section $\exp(\mathfrak h^\perp)$. Elsewhere use, for $z=(w,u)$ and $|w|>0$,

```math
 D(z)=
 \begin{pmatrix}
 I-(1-\bar u)ww^\dagger/|w|^2 & w\\ -w^\dagger & u
 \end{pmatrix}.
```

This has determinant one by the two-dimensional plane spanned by $(w,0)$ and $`e_N`$. The exceptional phase circle outside the local patch has zero reference measure and admits an arbitrary Borel choice. Choose the patch by distance to $`e_N`$. The sections are equivariant for the transformations below, and $`\|D(z)-D(z_0)\|\le C|z-z_0|`$ whenever $`z_0`$ is sufficiently near $`e_N`$. This last estimate follows locally by smoothness and elsewhere by boundedness and separation, so no global smooth section is needed.

Fix **all** $V$'s arbitrarily. Denote by $q=(s,z)$ the remaining variables. With $`\ell(z)=1-\operatorname{Re}z_N=|z-e_N|^2/2`$, their classical energy before division by $g^2$ is

```math
 H_V(q)=\sum_x\lambda(s_x^2-R^2)^2
  +\sum_{xy}\big[\tfrac12(s_x-s_y)^2+s_xs_y\ell(z_{xy})\big]
  -b_N\sum_p\operatorname{ReTr}U_p .
```

The reference measures are $`s_x^{2N-1}ds_x`$ and sphere measure. In a fixed smooth tangent chart about $`e_N`$, consider $`|s_x-R|\le1`$ and angular coordinates of norm at most $1/R$. Simultaneously replace each variable by the local minimizer of its single-coordinate classical energy with the other coordinates fixed. This is a contraction in sup norm for large $R$, uniformly in volume and $V$. In fact each single-coordinate Hessian exceeds $cR^2 I$ on this box. Its gradient at $R$ or at the angular origin is $O(1)$, since $`s_y\ell(z)=O(R^{-1})`$ and the plaquette derivatives are bounded there. Every mixed derivative is $O(1)$, using $`s_y\partial\ell=O(1)`$, and the incidence degree is bounded. The minimizer lies in the interior at distance $O(R^{-2})$ from the respective center and its response has row norm $O(R^{-2})$ by implicit differentiation. Let $`q^*`$ be the unique fixed point in the box.

For each scalar or angular coordinate define

```math
 H_i(v)=H_V(v,q_{\ne i}^*)-H_V(q^*).
```

Globally $`H_i(v)\ge cR^2|v-q_i^*|^2`$, and locally on a fixed small ball the matching upper bound holds. For the scalar, at $`a=s_x^*`$ the potential minus its tangent plane is exactly

```math
 \lambda(s-a)^2[(s+a)^2+2(a^2-R^2)] .
```

The remaining bond term contributes $d(s-a)^2$ after using stationarity. For the angle, the local claim follows from the Hessian on a fixed small chart. Away from that chart the mass term $`s_x^*s_y^*\ell(z)`$ dominates the bounded Wilson differences. Normalize each single-coordinate reference multiplied by $`e^{-H_i/g^2}`$ to $`\nu_i`$. With $`X_i=R|q_i-q_i^*|/g`$ one has

```math
 \sup_i\int e^{c' X_i^2}\,d\nu_i\le C\qquad(0<g\le1)
 \tag{14}
```

for small fixed $c'>0$. For the scalar, bound the normalization below on $|s-a|\le g/R$ and above by the Gaussian times the polynomial $s^{2N-1}$. For the sphere use the fixed local chart and the Gaussian tail outside. The constants in (14) are independent of the residual configuration, including rough $V$'s.

Subtract $`H_V(q^*)+\sum_i H_i(q_i)`$ and divide by $g^2$. The remainder is a sum of bond and plaquette terms $`A_\alpha`$ on coordinate supports $`S_\alpha`$ of size at most four, satisfying

```math
 |A_\alpha|\le \frac C R\sum_{i\in S_\alpha}X_i^2 .
 \tag{15}
```

Indeed, with increments from $`q^*`$, the bond remainder before division is bounded by
$`C(|\Delta s_x\Delta s_y|+R(|\Delta s_x|+|\Delta s_y|)|\Delta z_e|)`$.
For a plaquette, expansion in matrix increments contains at least two increments after subtraction. The Lipschitz estimate from $`z_i^*`$ and bounded group factors give $`C\sum_{i<j}|\Delta z_i\Delta z_j|`$. This proves (15) even for very large radial deviations.

We give the product-measure estimate used in the polymer expansion, following the summability criterion of [Kotecký and Preiss](#references). Set $`f_\alpha=e^{-A_\alpha}-1`$. In any fixed $`L^p(\otimes\nu_i)`$ its norm is $`\le C_p/R`$ by (14), (15) and $|e^{-x}-1|\le |x|e^{|x|}$. Insert the two factors $`1+uF_D`$, $`1+vJ_E`$ as extra labels. Choose an integer $p$ greater than the maximum number of incident labels at a single coordinate including both tests. Repeated Hölder integration in each product coordinate bounds the absolute expectation of a product of distinct labels by the product of these $L^p$ norms. Expand all factors and take connected components under support intersection. Disjoint components integrate independently. The result is a hard-core gas of connected label sets $P$ with support the union $S(P)$.

One can weight every ordinary label by $R^{1/2}$. For these weighted bounds $`a_\alpha`$, including test labels of size $`|u|\|F\|_\infty,|v|\|J\|_\infty`$, choose $R$ large and the two radii small depending only on support sizes and sup norms. This ensures $`\sup_i\sum_{\alpha:i\in S_\alpha}a_\alpha e^{2|S_\alpha|}\le1/4`$. Then

```math
 \sup_i \sum_{P:\,i\in S(P)} e^{|S(P)|}
                              \prod_{\alpha\in P} a_\alpha\le1/4 .
```

Indeed dominate connected sets by rooted spanning trees of labels, assigning the root through $i$. Children at a parent of support $S$ have total subtree sum at most $|S|/4$ by induction on height, so unordered children cost at most $e^{|S|/4}$. The extra factor $e^{|S(P)|}$ is absorbed by the product of $`e^{|S_\alpha|}`$. The hard-core cluster expansion now converges by the Kotecký–Preiss condition with size $|S(P)|$. Its log terms involving a fixed test label have uniformly bounded absolute weighted sum. Differentiating once in each test reads the conditional covariance. Every resulting term is connected from $D$ to $E$, requiring at least $`c\,d(D,E)`$ ordinary labels since their supports have bounded diameter. Removing the weight gives $`C_{F,J} e^{-c\log R\,d(D,E)}`$ for the covariance at **every** $V$.

The global phase $h\mapsto e^{i\alpha}h$ in unitary coordinates is conjugation of links by

```math
 k_\alpha=\operatorname{diag}(e^{i\alpha/(N-1)}I_{N-1},e^{-i\alpha}).
```

It fixes every $V$ and rotates $z$ by $`e^{i\alpha} k_\alpha`$. The sections above are equivariant because this conjugation preserves $\mathfrak h^\perp$ and the explicit formula has the stated block equivariance. For $N=3$, compose complex conjugation with $`\operatorname{diag}(i\sigma_2,1)`$ as a gauge transformation. It fixes $V$ since $`i\sigma_2\,\overline V\,(i\sigma_2)^{-1}=V`$ for $V\in SU(2)$. Both sections also respect this transformation. Hence either kind of test in the stated sectors has conditional mean zero at every $V$. Integrating the uniform conditional covariance thus proves the asserted full correlation estimate. Reflection positivity and projection onto the symmetry sectors give the corresponding spectral bound by the same moment argument as for (10). Existence of periodic subsequential limits at these parameters follows, for example, from the radial moment bound proved before (2), whose integration-by-parts proof needs no positive $\delta$.

For $N>3$ the same conjugation would act nontrivially on the residual group. Even for $N=3$, products of odd tests are even and their conditional expectations can depend on $V$. The bound is therefore deliberately restricted to the specified symmetry subspaces.

### Stability under heavy-field integration at fixed coupling

At *fixed* $`g,\lambda,b_N>0`$, a strict box inequality (5) for **pure** $H$ Wilson links with coefficient $`b_N/g^2`$, some side $L$ and rate $m>0$, implies an infinite-volume gap for the full model for all sufficiently large bare $R$. This makes one direction of the decoupling reduction quantitative.

Here a simpler product expansion avoids the dependence of $`q^*(V)`$ on all links. Use radial reference proportional to $s^{2N-1}\exp[-\lambda(s^2-R^2)^2/g^2]$ and angular reference proportional to $\exp[-R^2\ell(z)/g^2]$, separately normalized. Retain the pure $H$ Wilson factor. With $`X_s=R|s-R|/g`$ and $`X_z=R|z-e_N|/g`$, (14) holds for $R$ sufficiently large. Bond remainders are

```math
 g^{-2}\big[\tfrac12(s_x-s_y)^2+(s_xs_y-R^2)\ell(z_e)\big].
```

They obey (15) by $`\ell(z)\le |z-e_N|`$ and $\ell\le2$. Plaquette differences are bounded by $`C(gR)^{-1}\sum_{i\in p} X_{z_i}`$, using $`\|D(z)-I\|\le C|z-e_N|`$. Thus the same expansion goes through with $L^p$ label bounds $`C_{p,g}/R`$, with dependence on $V$ confined exactly to the plaquettes read by each label.

Grouping connected log terms by their footprint of residual links gives an exact perturbation $`\sum_X\Phi_X(V)`$ of the pure $H$ log-weight up to constants. For any fixed $a>0$ and sufficiently large $R$,

```math
 \sup_i\sum_{X\ni i} e^{a\operatorname{diam}X}
                        \|\Phi_X\|_\infty\le C_{a,g}/R .
 \tag{16}
```

To see this, retain each cluster separately if necessary. A site of the footprint is incident to a participating plaquette, so the rooted estimate applies. The diameter is at most a fixed multiple of the number of labels counted with multiplicity. Pay the weight by increasing each ordinary activity by $e^{Ca}$ and reserve the first $`C_{a,g}/R`$ at the root. This construction works on tori with the same bounds, and clusters seen at any fixed radius agree in the limit by the weighted tail. With one fixed bounded test as an extra label, its conditional expectation has an analogous expansion with one marked support and an exponentially summable tail. Its conditional covariance with a second bounded test decays by the preceding product expansion.

For a block of the prescribed side $L$, the conditional log-weight perturbation from (16) has sup norm $`O_{L,g}(R^{-1})`$ after exterior-only constants are removed. Thus the finite set of exterior discrepancies sharing a plaquette with the block gives $`O_{L,m,g}(R^{-1})`$ total increase in (5) by the triangle inequality and the total variation estimate. For all other exterior discrepancies the pure conditional is unchanged. Their effects are bounded using only the perturbations hitting both the exterior link and the block, so the sum after the Hamming weights is $`O_{L,m,g}(R^{-1})`$ by (16) with $a>m$ and a little room for polynomial volume. Strictness of the pure box inequality is preserved. Applying (10) and then the conditional covariance decomposition proves the statement. The constants can deteriorate rapidly as $g\downarrow0$. For fixed $g$, the argument handles all finite volumes uniformly once the pure criterion holds.

## Remaining infrared issue

The unconditional results here are the exact radial comparison valid under the stated bare tuning, the strong-coupling region (12), finite-volume decoupling (13), and the restricted large-bare-radius symmetry-sector bounds. At fixed physical couplings, the bare radii and the Wilson coefficients go in opposite directions from the simple sufficient regions. The specific unproved step for the full vacuum via the compact-link method is (11). Neither (13) nor (16) would justify claiming a continuum result from a pure-gauge theorem alone. A uniform passage between large bare radius and fixed physical radius would itself require new estimates. The conditional U(1)-charge argument does not imply a mass gap for the vacuum algebra generated by neutral density and current insertions.

## Alternative finite certificate directly at the physical mesh

[Paper II](sun_terminal.tex) gives a second sufficient condition at one physical scale for the proposed ultraviolet trajectory. It uses the single fixed limiting finite-range real reference formed from the clipped action and the zero-source short terms. In one cube of side $l=65536h$, assume a common lower bound of mass $1-p$ for the joint marginal beyond distance $h$ from any changed part of the exterior, plus probability at most $p$ of any central $h$-cube flag at vacuum exterior. Here $p$ is a sufficiently small numerical constant independent of the coupling, $h$ covers the interaction range and $`l\le g_*^{-P/5}`$. An explicit coupled randomized heat-bath scheme gives a finite sequence of local maps which forget all inputs on a cell with high probability. Its backward histories organize the full signed $E,K$ perturbations including the exact flag coverage into an absolutely convergent gas. This yields a conditional rate $c/l$ in terminal units from one box comparison while retaining all signed terms. In particular the box comparison is about an auxiliary **positive** finite-range action, free of ultraviolet remainder labels. Its physical-scale common marginal lower bound is the remaining unproved inequality.

## References

1. R. L. Dobrushin and S. B. Shlosman, [Completely analytical interactions. Constructive description](https://doi.org/10.1007/BF01011153). *Journal of Statistical Physics* **46** (1987), 983–1014.
2. E. Fradkin and S. H. Shenker, [Phase diagrams of lattice gauge theories with Higgs fields](https://doi.org/10.1103/PhysRevD.19.3682). *Physical Review D* **19** (1979), 3682–3697.
3. R. Kotecký and D. Preiss, [Cluster expansion for abstract polymer models](https://doi.org/10.1007/BF01211762). *Communications in Mathematical Physics* **103** (1986), 491–498.
4. K. Osterwalder and E. Seiler, [Gauge field theories on a lattice](https://doi.org/10.1016/0003-4916(78)90039-8). *Annals of Physics* **110** (1978), 440–471.
5. P. Rebeschini and R. van Handel, [Comparison theorems for Gibbs measures](https://arxiv.org/abs/1308.4117). *Journal of Statistical Physics* **157** (2014), 234–281.
6. B. Bringmann, S. Cao, M. Hairer and W. Zhao, [Construction of the 2D non-Abelian Yang–Mills–Higgs measure via stochastic quantisation](https://arxiv.org/abs/2611.03640). Preprint, arXiv:2611.03640 (2026).
