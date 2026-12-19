"""Finite diagnostics for the large-N paper. These are not convergence proofs."""
from __future__ import annotations

from decimal import Decimal, localcontext
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import atan, comb, exp, expm1, factorial, log, pi, sqrt
from pathlib import Path
import re

import numpy as np
from scipy.special import exp1, k0
from scipy.integrate import quad

from areas import polygon_lasso, value, word_formula
from contact import chord_data, coefficient, weight
from straight import C_POL, C_Q, expansion, heat_coefficient, heat_loss, line_loss

ROOT = Path(__file__).resolve().parent


def check_area_examples():
    unit = [(0, 0), (1, 0), (1, 1), (0, 1)]
    assert polygon_lasso(unit).formula() == {Q(1, 2): (Q(1),)}
    assert polygon_lasso(unit * 2).formula() == {Q(1): (1, -1)}
    assert polygon_lasso(unit * 3).formula() == {Q(3, 2): (1, -3, Q(3, 2))}
    assert polygon_lasso(unit + unit[::-1]).formula() == {0: (1,)}
    assert polygon_lasso([(0, 0), (3, 0), (1, 0)]).formula() == {0: (1,)}
    assert polygon_lasso([(0, 0)]).formula() == {0: (1,)}
    # A diagonal cut and a partially retraced edge.
    walk = unit + [(0, 0), (1, 1), (1, 0), (Q(1, 3), 0)]
    assert polygon_lasso(walk).formula() == {Q(1, 4): (1,)}
    assert polygon_lasso([(0, 0), (2, 2), (0, 2), (2, 0)]).formula() == {
        1: (1,)}
    star = [(0, 3), (3, -2), (-3, 1), (3, 1), (-3, -2)]
    expected = {Q(15, 2): (1, -Q(423, 130))}
    for i in range(5):
        shifted = star[i:] + star[:i]
        assert polygon_lasso(shifted).formula() == expected
        assert polygon_lasso(shifted[::-1]).formula() == expected
        # Determinant-one rational affine map with translation.
        skew = [(x + 3*y + 11, y - 7) for x, y in shifted]
        assert polygon_lasso(skew).formula() == expected
    assert word_formula((1, 2, -1, -2), (2, 3)) == {
        2: (1,), 3: (1,), 5: (-1,)}
    # Two nested squares with a common basepoint and opposite orientations.
    outer = [(0, 0), (4, 0), (4, 4), (0, 4), (0, 0)]
    inner = [(1, 1), (1, 2), (2, 2), (2, 1), (1, 1)]
    assert polygon_lasso(outer + inner).formula() == {Q(15, 2): (1,)}
    # Large cancellations both inside a polynomial and between exponentials.
    turns = word_formula((1,)*72, (1,))
    assert value(turns, "4/3", 18) == Decimal("-0.000803839347603705276")
    assert len(word_formula((-1,)*1200, (1,))[600]) == 1200
    assert value(word_formula((1, 1), (1,)), 1) == 0
    assert value({0: (1,), 1: (-1,)}, Q(1, 10**65), 18) == Decimal("1e-65")
    assert word_formula((1, 2, -1, -2), (0, 1)) == {0: (1,)}
    print("PASS  polygon faces, overlaps, nested loops, repeated windings and star")


@lru_cache(None)
def partitions(n):
    """Enumerate noncrossing partitions by the block containing position zero."""
    if not n:
        return ((),)
    out = []
    for mask in range(1 << (n - 1)):
        block = (0,) + tuple(j for j in range(1, n) if mask & (1 << (j - 1)))
        gaps = []
        for a, b in zip(block, block[1:] + (n,)):
            gaps.append([tuple(tuple(j+a+1 for j in part) for part in partition)
                         for partition in partitions(b-a-1)])
        for pieces in product(*gaps):
            out.append((block,) + sum(pieces, ()))
    assert len(out) == comb(2*n, n) // (n+1)
    return tuple(out)


def winding(n, time):
    n = abs(n)
    if not n:
        return 1.0
    return exp(-time*n/2)*sum(comb(n, k+1)*(-n*time)**k/factorial(k)
                               for k in range(n))/n


def free_moment(word, times):
    """Independent check via free cumulants of single-face laguerre laws."""
    @lru_cache(None)
    def cumulant(face, signs):
        answer = winding(sum(signs), times[face-1])
        for partition in partitions(len(signs)):
            if len(partition) > 1:
                term = 1.
                for block in partition:
                    term *= cumulant(face, tuple(signs[i] for i in block))
                answer -= term
        return answer

    total = 0.
    for partition in partitions(len(word)):
        term = 1.
        for block in partition:
            face = abs(word[block[0]])
            if any(abs(word[i]) != face for i in block):
                term = 0.
                break
            term *= cumulant(face, tuple(1 if word[i] > 0 else -1 for i in block))
        total += term
    return total


def check_free_moments():
    areas = (Q(3, 7), Q(5, 3), Q(2, 9))
    alpha = Q(7, 11)
    times = tuple(float(a*alpha) for a in areas)
    rng = np.random.default_rng(420715)
    words = [tuple(map(int, rng.choice([-3, -2, -1, 1, 2, 3], size=n)))
             for n in range(1, 10) for _ in range(11)]
    words += [(1, 2, -1, 2, -1, -2, 1, 3), (1, 2, -1, -2), (1,)*8]
    for word in words:
        expr = word_formula(word, areas)
        assert value(expr, 0) == 1
        got = float(value(expr, alpha))
        expected = free_moment(word, times)
        assert abs(got-expected) < 4e-12, (word, expr, expected, got)
    print(f"PASS  exact cut recursion against free cumulants on {len(words)} signed words")


def check_crossings():
    origin = (0, 0)
    examples = [
        ([(1, 0), (1, -1), (0, -1)], [(0, 1), (-1, 1), (-1, 0)]),
        ([(2, 0), (2, 2), (-2, 2), (-2, -2), (0, -2)],
         [(0, 1), (1, 1), (1, -1), (-1, -1), (-1, 0)]),
    ]
    # Signed outward-right triangular detours sweeping exactly u each.
    with localcontext() as ctx:
        ctx.prec = 52
        def at(vertices):
            return value(polygon_lasso(vertices).formula(), Q(2, 3), digits=50)
        for first, second in examples:
            def deformed(u):
                east = [(Q(1, 8), 0), (Q(1, 4), -8*u), (Q(3, 8), 0)]
                west = [(-Q(3, 8), 0), (-Q(1, 4), 8*u), (-Q(1, 8), 0)]
                return at([origin] + east + first + [origin] + second + west)
            eps = Q(1, 10**11)
            derivative = (deformed(eps) - deformed(-eps)) * Decimal(10**11)/2
            split = at([origin] + first)*at([origin] + second)*2/3
            assert abs(derivative-split) < Decimal("1e-20"), (derivative, split)
    print("PASS  crossing derivative on a figure eight and an overlapping pair")


def su_basis(n):
    out = []
    for j in range(n):
        for k in range(j):
            e = np.zeros((n, n), dtype=complex)
            e[j, k] = 1 / np.sqrt(2*n)
            out.extend([e-e.T, 1j*(e+e.T)])
        if j:
            out.append(1j*np.diag([1]*j + [-j] + [0]*(n-j-1))/np.sqrt(n*j*(j+1)))
    return np.array(out)


def check_colors():
    rng = np.random.default_rng(102)
    for n in (2, 3, 7):
        g = su_basis(n)
        gram = -n*np.einsum("aij,bji->ab", g, g)
        assert np.max(abs(gram - np.eye(n*n-1))) < 1e-14
        def mat():
            return rng.normal(size=(n, n)) + 1j*rng.normal(size=(n, n))
        a, b = mat(), mat()
        def tr(m):
            return np.trace(m)/n
        assert np.max(abs(sum(x@a@x for x in g)+tr(a)*np.eye(n)-a/n**2)) < 1e-13
        expected = (tr(a)*tr(b)-tr(a@b))/n**2
        assert abs(sum(tr(x@a)*tr(x@b) for x in g)-expected) < 1e-13
        assert np.max(abs(sum(x@x for x in g)+(1-n**-2)*np.eye(n))) < 1e-13
    print("PASS  SU(N) metric, Casimir, split and join contractions")


def check_ward():
    n, side, mesh, mass = 3, 4, .25, 6.0
    g = su_basis(n)
    rng = np.random.default_rng(124)
    def noise():
        return np.einsum("a,aij->ij", rng.normal(size=len(g)), g)
    vertices = list(product(range(side), repeat=2))
    edges = [(p, ((p[0]+dx) % side, (p[1]+dy) % side))
             for p in vertices for dx, dy in [(1, 0), (0, 1)]]
    block = {x: slice(i*n, (i+1)*n) for i, x in enumerate(vertices)}
    size = n*len(vertices)
    h = (mass+4/mesh**2)*np.eye(size)
    for x, y in edges:
        h[block[x], block[y]] = h[block[y], block[x]] = -np.eye(n)/mesh**2
    c = np.linalg.inv(h)
    chi = np.diag(np.repeat(rng.uniform(size=len(vertices)), n))

    def quadratic(a):
        first = np.zeros((size, size), dtype=complex)
        second = np.zeros_like(first)
        for (x, y), m in zip(edges, a):
            i, j = block[x], block[y]
            first[i, j], first[j, i] = -m/mesh, m/mesh
            second[i, j] = second[j, i] = -(m@m)/2
        assert abs(np.trace(chi@c@first@c)) < 1e-13
        return np.trace(chi@c@(first@c@first-second)@c)/n

    field = np.array([noise() for _ in edges])
    potential = {x: noise() for x in vertices}
    exact = np.array([(potential[y]-potential[x])/mesh for x, y in edges])
    assert abs(quadratic(exact)) < 1e-12
    assert abs(quadratic(field+exact)-quadratic(field)) < 1e-12
    assert abs(quadratic(field)) > 1e-6
    print("PASS  localized resolvent Hessian vanishes in gradient directions")


def q_square(d):
    a = 1/d
    u = (2/a*np.sin(pi*a*np.arange(d)/2))**2
    answer = np.sum(1/u[1:])
    for j in range(1, d, 32):
        answer += np.sum(1/(u[None, :]+u[j:j+32, None]))
    return answer-log(d)/(2*pi)


def check_constants():
    from math import lgamma
    gamma = np.euler_gamma
    q = 1/6 + (2*gamma+log(64/pi)+2*(lgamma(.75)-lgamma(.25)))/(4*pi)
    d0 = .25+(gamma-log(2*pi))/(2*pi)+sum(
        1/(j*expm1(2*pi*j)) for j in range(1, 8))/pi
    assert abs(d0+log(32)/(4*pi)-C_Q) < 2e-15
    # Independent evaluation by Euler's transformation of beta'(1).
    odds = np.arange(1, 302, 2)
    series = -np.log(odds)/odds
    derivative = 0.
    while series.size:
        derivative += series[0]/2
        series = (series[:-1]-series[1:])/2
    q_beta = 1/6+(gamma+log(32/pi**2))/(4*pi)+derivative/pi**2
    assert abs(q-q_beta) < 2e-14
    r = 160
    coord = np.arange(-r, r+1, dtype=float)**2
    points = coord[None, :] + coord[:, None]
    z = points[points > 0]
    bessel = log(32)/(4*pi)-1/12 + np.sum(
        k0(2*np.sqrt(z))/(2*pi) + 1/(4*pi*pi*z*(1+pi*pi*z)))
    assert 0 < q-bessel < 1e-6
    # Mesh comparisons include a one-step Richardson extrapolation.
    q1, q2 = q_square(512), q_square(1024)
    assert abs(q2-q) < abs(q1-q) < 4e-4
    assert abs(2*q2-q1-q) < 5e-7

    def angular_integral(k, mass):
        def integrand(x):
            return 1/(mass + x*(1-x)*k*k)
        return quad(integrand, 0, 1, epsabs=1e-13)[0]/(4*pi)

    # Independent polar integration of 4 p_perp^2 C(p)^2 C(p+k).
    # The stable angular average of sin^2/(A+B cos) is 1/(A+sqrt(A^2-B^2)).
    for k, mass in [(0, 2.1), (.3, 7.), (11., 1.7)]:
        def radial(p):
            a = p*p+mass+k*k
            b = np.sqrt(((p-k)**2+mass)*((p+k)**2+mass))
            return 2/pi*p**3/((p*p+mass)**2*(a+b))
        actual = quad(radial, 0, np.inf, epsabs=1e-13)[0]
        assert abs(actual-angular_integral(k, mass)) < 1e-12

    cpol = q+(3-gamma-log(32))/(4*pi)
    assert abs(cpol-0.2427546512105853) < 5e-15
    print(f"PASS  finite parts c_Q={q:.12f}, c_pol={cpol:.12f}, transverse integral")


def winding_mean(n, order=28):
    """Mean square winding integral via the time differences of a Gaussian loop.

    In equal time cells integrate the log singularity analytically. On other
    cells use a product Gauss rule, grouped by cyclic separation.
    """
    u, w = np.polynomial.legendre.leggauss(order)
    u, w = (1+u)/2, w/2
    same = log((1-1/n)/n)-3
    other = 0.
    for j in range(1, n):
        delta = (j+u[None, :]-u[:, None])/n
        raw = ((1-u[:, None])**2 + j-1+u[None, :]**2)/n
        other += w @ np.log(raw-delta**2) @ w
    return ((same+other)/n-same)/(2*pi)


def check_bridges():
    # n=3 gives a single triangle; the absolute Gaussian determinant is explicit.
    # Each coordinate pair has covariance determinant 4/27.
    assert abs(winding_mean(3, 120) - 1/np.sqrt(27)) < 1e-7
    errors = [abs(2*pi*winding_mean(n)-log(n)-1) for n in (16, 128, 1024)]
    assert errors[-1] < errors[1] < errors[0] and errors[-1] < .01, errors
    for r, s in [(.2, 19.), (.7, 3.5), (3., 1.)]:
        actual = quad(lambda t: exp(-s*t-r*r/(4*t))/(4*pi*t),
                      0, np.inf, epsabs=1e-13)[0]
        assert abs(actual-k0(r*np.sqrt(s))/(2*pi)) < 1e-12
    print("PASS  polygon winding normalization and free heat transform")


def check_contacts():
    # In these examples the chord runs from (0,0) to (1,0). Replace it
    # by upper and lower triangles of area u, then compare with the signed
    # split-loop prediction without differentiating the recursion.
    x, y = (1, 0), (0, 0)
    cases = [
        ([x, y], -1, 0),
        ([x, (1, 1), (0, 1), y], 0, 0),
        ([x, (1, 1), (0, 1), y, x, (1, -1), (0, -1), y], 1, 1),
        ([x, (2, 0), (2, 1), (1, 1), x, y, (-1, 0), (-1, -1), (0, -1), y], -1, 1),
        ([x, y, x, y], -1, 0),
    ]
    alpha = Q(2, 3)
    with localcontext() as ctx:
        ctx.prec = 52
        for path, sign, rate in cases:
            d, base, contacts = chord_data(path)
            target = sign*value({rate: (1,)}, alpha, digits=50)
            expected = float(target)*float(alpha)*sqrt(pi)/(8*sqrt(2))
            assert abs(coefficient(d, contacts, alpha)-expected) < 1e-14

            def slope(k):
                def detour(n):
                    middle = (Q(1, 2), Q(2*n, k))
                    return value(polygon_lasso(path + [middle]).formula(), alpha, 50)
                return k*(detour(1) + detour(-1) - 2*value(base, alpha, 50))

            k = 10**11
            derivative = 2*slope(2*k) - slope(k)
            assert abs(derivative - 2*target/3) < Decimal("1e-20"), (derivative, target)

    # A partial encounter on a diagonal. Subdivision and reversal
    # preserve the coefficient. An isolated transverse visit costs zero.
    path = [(0, 0), (1, 1), (2, 0), (3, 3)]
    d, closed, contacts = chord_data(path)
    assert len(contacts) == 1 and (contacts[0].a, contacts[0].b) == (Q(2, 3), Q(1))
    ref = coefficient(d, contacts, alpha)
    for test in (path[::-1], [path[0], (Q(1, 2), Q(1, 2))] + path[1:]):
        length, loop, terms = chord_data(test)
        assert loop == closed and abs(coefficient(length, terms, alpha)-ref) < 1e-14
    assert not chord_data([(0, 0), (1, 1), (0, 1), (1, 0)])[2]
    for a, b in [(0, 1), (Q(1, 7), Q(1, 3)), (Q(2, 3), 1), (0, Q(1, 10**7))]:
        direct = quad(lambda u: sqrt(u*(1-u)), float(a), float(b), epsabs=1e-23)[0]
        assert abs(weight(a, b)-direct) < 1e-12*direct
    print("PASS  signed chord contacts, two-sided area derivatives and interval weights")


def check_straight():
    # Earlier integral in the proof before the integration by parts.
    def original(d):
        scale = d*d/4

        def integrand(r):
            w = (atan(1/r) - r*(r*r-1)/(1+r*r)**2)/4
            h = r/(1+r*r)**3
            z = scale*r*r
            e = exp1(z)
            return (scale*(w-h)*(-expm1(-z)/z+e) + h*(np.euler_gamma+log(z)+e))/pi

        return quad(integrand, 0, np.inf, epsabs=1e-12, epsrel=1e-12)[0]

    assert heat_loss(0) == line_loss(0) == 0.
    assert abs(heat_coefficient(0) - C_POL + 1/(4*pi)) < 1e-15
    for d in (.05, .5, 1., 2., 4., 8., 16., 32.):
        assert abs(original(d)-heat_loss(d)) < 2e-12
    # Direct Laplace transform versus the one-dimensional K_1 integral.
    for d, s, alpha in ((.5, 36., 1.), (2., 100., 1.), (4., 144., .2)):
        def kernel(t):
            exponent = t + d*d/(4*t)
            if exponent > 740:
                return 0.
            return exp(-exponent)*(heat_coefficient(d/sqrt(t)) + log(s/t)/(4*pi))

        actual = quad(kernel, 0, np.inf, epsabs=2e-12, epsrel=2e-11)[0]
        free, first = expansion(d, s, alpha)
        assert abs(actual - first*4*pi*s/alpha) < 2e-11
        assert abs(free-k0(d)/(2*pi)) < 1e-15 and line_loss(d) > 0
    print("PASS  straight-line heat coefficient and first Green function correction")


def check_tex():
    used = set()
    def include(name):
        if name not in used:
            used.add(name)
            s = (ROOT / (name+".tex")).read_text(encoding="utf-8")
            for inc in re.findall(r"\\input\{([a-zA-Z0-9_-]+)\}", s):
                include(inc)
    include("main")
    unused = {p.stem for p in ROOT.glob("*.tex")}-used
    assert not unused, sorted(unused)
    s = "\n".join((ROOT / (name+".tex")).read_text(encoding="utf-8") for name in used)
    labels = re.findall(r"\\label\{([^}]+)\}", s)
    refs = re.findall(r"\\(?:eq)?ref\{([^}]+)\}", s)
    assert len(set(labels)) == len(labels), "duplicate TeX labels"
    assert not set(refs)-set(labels), sorted(set(refs)-set(labels))
    citations = {a.strip() for x in re.findall(r"\\cite\{([^}]+)\}", s)
                 for a in x.split(",")}
    bib = set(re.findall(r"\\bibitem\{([^}]+)\}", s))
    assert not citations-bib, sorted(citations-bib)
    print(f"PASS  {len(used)} TeX files, {len(labels)} labels and {len(citations)} citation keys")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run the diagnostics with Python assertions enabled")
    check_area_examples()
    check_free_moments()
    check_crossings()
    check_colors()
    check_ward()
    check_constants()
    check_bridges()
    check_straight()
    check_contacts()
    check_tex()
