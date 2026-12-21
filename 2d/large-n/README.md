# Wilson loops and Higgs lines at large N in the plane

[Read the manuscript](../../docs/planar-large-n.pdf) · [LaTeX](main.tex) · [Loop calculator](areas.py) · [Fixed path](contact.py) · [Straight line](straight.py) · [Finite checks](checks.py)

**Research draft awaiting independent mathematical review.** The paper proposes a joint continuum, infinite-volume and large-rank limit for two-dimensional SU(N) Yang–Mills theory with one complex fundamental Higgs field. It treats the heat-kernel gauge action at sufficiently large subtraction mass. [Section 1](model.tex) gives the hypotheses, the counterterms and the two main theorems.

A closed Wilson loop has the pure planar Yang–Mills value. A line with a Higgs field at each end remembers the scalar interaction through one effective squared mass. To compute the line, close it with a polygon sampled from a Brownian bridge, compute the loop by its faces, renormalize the mean and integrate over bridge duration.

## What converges

The metric on the Lie algebra is $-N\operatorname{Tr}(XY)$. A plaquette of area $a^2$ has heat time $\alpha a^2$ for generator $\Delta_G/2$. Keep $\alpha,v>0$ fixed. The coupling convention in the [companion planar paper](../planar/main.tex) is $g^2=\alpha/(2N)$, $\lambda=v/(8N)$ and $`\phi=\sqrt{2}\,z`$. The precise finite part of the mass subtraction matters.

| Observable | Proposed deterministic limit |
| --- | --- |
| $\operatorname{Tr}(U_\ell)/N$ on a closed loop | $\Phi(\ell)$, the pure planar master field |
| $z(x)^* U_\gamma z(y)/N$ on a line from $x$ to $y$ | $\mathsf L_{s_*}(\gamma)$, a traced magnetic Green function |
| $(\lvert z(x)\rvert^2-N c_a)/N$ | $h(s_*)$, the subtracted diagonal of that Green function |

The open random observables have both endpoints integrated against a test. The local square is also tested. These observables converge in every finite $L^p$ and joint moments factorize. For **prescribed, mutually distinct endpoints** the statement concerns Schwinger functions, meaning expectations of the products. A raw two-dimensional Higgs field has no point evaluation. [Section 18](paths.tex) gives the path topology and extends the results from polygons to rectifiable paths.

The torus side $L=2^\ell$ and rank $N$ go to infinity while $a=2^{-n}$ goes to zero, with no relation between their rates. One can also take periodic thermodynamic and continuum subsequences at each fixed rank first. The large-rank answer is common to every such selection. Fixed-rank uniqueness, small subtraction masses, and a number of Higgs flavors proportional to the rank are outside the result.

## Calculate a closed loop

For a simple loop of area $A$ the value is $e^{-\alpha A/2}$. Traversing it twice gives $(1-\alpha A)e^{-\alpha A}$. Two disjoint lobes of areas $A,B$ joined at a point give $e^{-\alpha(A+B)/2}$. The commutator of their lassos gives $e^{-\alpha A}+e^{-\alpha B}-e^{-\alpha(A+B)}$.

[Sections 2.2–2.3](polygons.tex) give a finite calculation for any polygon. Split at all crossings and overlaps, use a tree in the dual graph to express the loop as a word in faces, and recursively cut at pairs of occurrences of the same face. Each answer is a finite sum of polynomials in $\alpha$ times exponentials. The script uses exact rational arithmetic for face areas, rates and polynomial coefficients.

All commands here run from the **repository root**. The calculator uses only the Python standard library.

```sh
python3 2d/large-n/areas.py --polygon '[[0,3],[3,-2],[-3,1],[3,1],[-3,-2]]' --alpha 1/6
```

```text
Face areas = [63/26, 81/130, 12/5, 81/130, 63/26, 423/130]
Word = [-5, -6, -2, -4, -6, -1, -3]
Phi(alpha) = (1 - 423/130*alpha)*exp(-15/2*alpha)
Phi(1/6) = 0.131131041639856238
```

The loop closes automatically. Coordinates can be integers, finite decimals or quoted fractions such as `"2/3"`. The sign of a face letter records orientation. If the word and areas are already known, use

```sh
python3 2d/large-n/areas.py --word '[1,2,-1,-2]' --areas '[2,3]'
```

This prints `exp(-2*alpha) + exp(-3*alpha) - exp(-5*alpha)`. The optional numerical value uses exact rational evaluation of the polynomials and adaptive interval bounds on the exponentials. Both bounds must round to the same answer at the requested `--digits` precision. The number of subwords can grow quickly. This program evaluates finite loop formulas. The continuum line needs a further average and limit.

## Close an open line

For a path $\gamma$ from $x$ to $y$, sample a Brownian bridge from $y$ back to $x$ with generator $\Delta$ and duration $t$. Join samples at $0,t/n,\ldots,t$ by straight segments to obtain $b^{(n)}$. [Section 14](circles.tex) gives the formula

```math
B_t(\gamma)=
\frac{\exp[-\lvert x-y\rvert^2/(4t)+\alpha t c_{\rm pol}]}{4\pi t}
\lim_{n\to\infty}
\left(\frac{n}{t}\right)^{\alpha t/(4\pi)}
\mathbb E^t_{y,x}\Phi(\gamma b^{(n)}).
```

Here $c_{\rm pol}=0.242754651210585\ldots$ in this subtraction scheme. The renormalizing factor multiplies the **expectation**. The formula does not assert a pathwise limit along one Brownian trajectory.

```math
\mathsf L_s(\gamma)=\int_0^\infty e^{-st}B_t(\gamma)\,dt,\qquad
h(s)=\int_0^\infty\left(e^{-st}B_t(\mathrm{id}_x)-\frac{e^{-m^2t}}{4\pi t}\right)\,dt .
```

Use the first integral at $x\ne y$. In the second, use a constant path at $x$ and combine the two terms **before** integration. Solve $s_{\ast}=m^2+v h(s_{\ast})$ in $[m^2-1,m^2+1]$ and evaluate the line at $s_*$. [Section 11](geometry.tex) also gives a sum over square-grid walks ordered by length, with a truncation bound at fixed spacing.

## Two ways to take the large-mass limit

### Fixed endpoints and a fixed polygon

Let $d=\lvert x-y\rvert>0$ and close the line by its straight return chord $c=[yx]$. Divide by the free kernel at the same squared mass $s$. [Section 20](chord.tex) gives the leading term for every rectifiable line. For a polygon, [Section 20.4](contact.tex) gives the first correction too.

```math
\frac{\mathsf L_s(\gamma)}{K_0(\sqrt{s}\,d)/(2\pi)}
=\Phi(\gamma c)+\alpha\sqrt{\frac{d}{2\pi}}\,T(\gamma)\,s^{-1/4}
+O_{\alpha,\gamma}(s^{-7/24}).
```

To find $T$, inspect each traversal of a segment shared with the chord. Pick a point on the shared segment and cut the closed walk at the two visits. Multiply the two resulting loop values. Give this product sign $+1$ for travel along the chord and $-1$ for travel against it. Multiply by $`d\int_a^b\sqrt{u(1-u)}\,du`$, where $a,b$ are the fractional positions measured from $y$ along the chord. Sum over all such traversals. Isolated crossings with the chord contribute zero to $T$.

A straight path has leading ratio one and $T=-\pi d/8$. The following two examples have opposite signs for the correction. In the second, two unit squares lie on opposite sides of the chord. The split values are both $e^{-\alpha/2}$.

```sh
python3 -B 2d/large-n/contact.py --path '[[0,0],[2,0]]' --alpha 1
python3 -B 2d/large-n/contact.py --path '[[1,0],[1,1],[0,1],[0,0],[1,0],[1,-1],[0,-1],[0,0]]' --alpha 1
```

| Path | Leading ratio | Coefficient of $s^{-1/4}$ |
| --- | ---: | ---: |
| Straight, length two | $1$ | $-0.443113462726$ |
| Two squares, length-one chord | $e^{-1}$ | $+0.057633563056$ |

[The chord calculator](contact.py) takes an open list of vertices. It computes the loops and the overlap positions with rational arithmetic. It uses floating point for the elementary weights and the final coefficient. It needs only the standard library.

### Separation of order the inverse mass

For a straight line of physical length $d/\sqrt{s}$, now holding the **scaled** distance $d$ fixed, [Section 15.10](coefficient.tex) reduces the first correction to a single integral with a modified Bessel function. [The numerical example](straight.py) requires NumPy and SciPy.

```sh
python3 -B 2d/large-n/straight.py --d 2 --s 100 --alpha 1
```

```text
Physical distance = 0.2
Unit-time a_1 = -0.0561100531222
Free line = 0.018126772836
First correction = 7.06210044952e-05
Large-s approximation = 0.0181973938405
```

Here `--s` is the effective squared mass supplied to the function. The script uses quadrature and truncates the asymptotic expansion after the first correction. The example gives no certified error at $s=100$ and does not estimate the mass threshold in Theorem 1.1.


## What happens at a crossing

Write the path as $A b C$, where $b$ runs from the first visit to the second at an isolated transverse double point. Label the four outward germs counterclockwise so that the visits are $e_3^{-1} e_1$ and $e_4^{-1} e_2$. Increase sectors 1 and 3 by the same area and decrease 2 and 4 by that area. For the line this is a local deformation with the ends held fixed. The Makeenko–Migdal equations are

```math
\mathcal D\Phi(A b C)=\alpha\Phi(b)\Phi(A C),\qquad
\mathcal D\mathsf L_{s_*}(A b C)=\alpha\Phi(b)\mathsf L_{s_*}(A C).
```

A straight line has no bounded face, but its value depends on its length. This is why an area derivative of a function of faces alone would miss part of the line problem. The [crossing proof](crossing.tex) controls the change in the closing Green function when the gauge field is resampled inside a small square. The [thin-strip argument](thin.tex) identifies the same right side as a jump of the normal first variation.

## Where to examine the proof

| Question | Sections and source |
| --- | --- |
| Why does the pure planar answer survive adding matter? | [2](master.tex) gives concentration at speed $N^2$. [3](frames.tex), [4](forms.tex) and [5](kernels.tex) give rank-uniform estimates. [6](ward.tex), [7](vacuum.tex) and [8](tilt.tex) bound the local cost of a single fundamental field at speed $N$. |
| How is the Higgs line obtained? | [9](limit.tex) constructs the magnetic inverse. [10](lines.tex) uses a relative entropy of order $o(N)$ on fixed regions at the root of the mass equation and treats separated endpoints by integration by parts. |
| Why is the geometric formula independent of axes? | [13](rotation.tex) compares rotated grids. [14](circles.tex) treats Gaussian steps and [14.5](scaling.tex) gives the mass shift under dilation. |
| What is the leading mass correction? | [12](response.tex) uses transverse Fourier modes. [15](asymptotic.tex) recovers the coefficient from integrated square winding of Gaussian polygons. |
| What shapes affect a line at large mass? | [15.10](coefficient.tex) gives explicit straight-line coefficients at scaled separation. [20](chord.tex) and [20.4](contact.tex) use the return chord at fixed separation. |
| What is known at large separation? | [19](straight.tex) gives the positive spectral measure of a straight line and bounds its exponential decay rate. This is a result about that observable. |

## Build and verify

Use GNU Make, latexmk and TeX Live with pdfLaTeX, Latin Modern, TikZ and the extra LaTeX packages. Use Python 3.9 or newer with NumPy and SciPy for the finite diagnostics.

```sh
make large-n
make check-large-n
```

The PDF is written to `docs/planar-large-n.pdf`. Temporary TeX files stay in `.build/large-n/`. The checks cover polygon examples, free cumulants versus the cut recursion, two crossing derivatives, SU(N) color contractions, the local resolvent Hessian, the subtraction constants, Gaussian polygon winding, the free heat transform, two independent integrals for the straight line, signed chord contacts and source references. For a check of the PDF links across the repository use `make check-papers` with PyMuPDF 1.26. These tests detect errors in finite identities, normalizations and links. The uniform estimates and continuum passages require mathematical review.
