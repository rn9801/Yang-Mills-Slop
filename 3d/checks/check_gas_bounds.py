"""Finite adversarial checks of the algebra in gas.tex.

Usage  python3 check_gas_bounds.py
Requires Python 3, NumPy and SciPy. The one-dimensional finite toy models
check the combinatorics and signs. They cannot validate analytic estimates,
uniformity in volume, or the scaling limit.
"""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import comb, factorial, log, pi

import numpy as np
from numpy.testing import assert_allclose
from scipy.integrate import quad
from scipy.special import gammainc, i1e


def powerset(a):
    a = tuple(a)
    for k in range(len(a) + 1):
        for c in combinations(a, k):
            yield frozenset(c)


def overlap(x, y):
    return x[0] <= y[1] and y[0] <= x[1]


def contains(x, j):
    return x[0] <= j <= x[1]


def interval_union(x):
    x = list(x)
    return min(s[0] for s in x), max(s[1] for s in x)


def components(supports):
    """Connected sets of indices in the intersection graph."""
    indices = set(range(len(supports)))
    while indices:
        comp = {indices.pop()}
        fringe = list(comp)
        while fringe:
            curr = fringe.pop()
            nbrs = {i for i in indices if overlap(supports[i], supports[curr])}
            indices -= nbrs
            comp.update(nbrs)
            fringe.extend(nbrs)
        yield comp


def connected(supports):
    return bool(supports) and len(next(components(supports))) == len(supports)


OUT = frozenset({0, 16})
FINE = frozenset({3, 13})
NOISE = frozenset({8})
# Each entry lists a support before enlargement, and a nonempty fine flag set.
K = (((3, 9), {3}), ((10, 13), {13}), ((3, 13), {3, 13}))
spin_sites = (3, 8, 13)
spin_values = tuple(product((-1, 1), repeat=len(spin_sites)))
nspins = len(spin_values)
one = (1,) * nspins


def mult(a, b):
    return tuple(x * y for x, y in zip(a, b))


def plus_one(a):
    # All elementary factors in the toy model have denominator 8.
    return tuple(8 + x for x in a)


def spin(x):
    i = spin_sites.index(x)
    return tuple(s[i] for s in spin_values)


def near(x):
    return min(spin_sites, key=lambda y: abs(x - y))


def trial_factor(x, shift=2, sign=1):
    return tuple(shift + sign * s for s in spin(near(x)))


def ball(x, k):
    return (x-k, x+k)


def factor_lists(seeds, klabels):
    """Compress H200, H300, H400, H500 to radii 2,3,4,5."""
    seeds = tuple(sorted(seeds))
    seed_supp = [ball(x, 5) for x in seeds]
    groups = [tuple(seeds[i] for i in c) for c in components(seed_supp)]
    grouped = [interval_union(ball(x, 5) for x in g) for g in groups]
    weights = [one for g in groups]
    counts = [0 for g in groups]
    for i, group in enumerate(groups):
        for x in group:
            assert contains(grouped[i], near(x))
            weights[i] = mult(weights[i], trial_factor(x, shift=3))
            counts[i] += 1
    mandatory, optional = [], []
    for j in klabels:
        (lo, hi), defects = K[j]
        f = one
        for x in defects:
            f = mult(f, tuple(2 if t < 0 else 0 for t in spin(x)))
        mandatory.append(((lo-1, hi+1), f, 1))
    for kind, anchors, radius in (("row", (3, 8, 13), 2), ("q", (3, 8, 9, 13), 3)):
        for x in anchors:
            if kind == "q" and any(contains(K[j][0], x) for j in klabels):
                continue
            # The negative answer at an omitted q must be local to its selected K.
            if kind == "q":
                f = tuple(-8 if s < 0 else 0 for s in spin(near(x)))
            else:
                f = trial_factor(x)
            owners = [i for i,g in enumerate(groups)
                      if any(abs(y-x) <= radius for y in g)]
            assert len(owners) <= 1
            if owners:
                i = owners[0]
                assert contains(grouped[i], near(x))
                weights[i] = mult(weights[i], plus_one(f))
                counts[i] += 1
            else:
                used = interval_union((ball(x, 4), ball(near(x), 0)))
                premature_mask = kind == "row" and any(contains(used, a) for a in OUT)
                optional.append((used, f, premature_mask))
    # An inherited coefficient can see the geometry through its local arguments.
    for x in (3, 13):
        optional.append((ball(x, 1), trial_factor(x, sign=(-1 if x in seeds else 1)), False))
    mandatory.extend(zip(grouped, weights, counts))
    return mandatory, optional


def sectors(out):
    for aux in powerset(FINE | NOISE):
        for klabels in powerset(range(len(K))):
            if any(overlap(K[i][0], K[j][0]) for i, j in combinations(klabels, 2)):
                continue
            # A forced label must be incident to fine seeds at all its recorded defects.
            if any(not K[i][1] <= aux for i in klabels):
                continue
            yield factor_lists(out | aux, klabels)


def expectation(f, n):
    return Fraction(sum(f), nspins * 8**n)


def check_component_identity():
    direct = Fraction(0)
    for mandatory, optional in sectors(OUT):
        w, n = one, 0
        for _, factor, count in mandatory:
            w, n = mult(w, factor), n + count
        for _, factor, _ in optional:
            w, n = mult(w, plus_one(factor)), n + 1
        direct += expectation(w, n)

    def assemble(catalog):
        # The union of a connected set of intervals is an interval.
        # Every listed interval owns precisely the exterior flags inside it.
        low = min(x[0] for x in catalog)
        high = max(x[1] for x in catalog)
        sums = {high+1: Fraction(1)}
        for x in range(high, low - 1, -1):
            sums[x] = 0 if x in OUT else sums[x+1]
            sums[x] += sum(v*sums[b+1] for (a,b),v in catalog.items() if a == x)
        return sums[low]

    catalog = defaultdict(Fraction)
    broken = defaultdict(Fraction)
    count = 0
    # Generate a candidate isolated component from its own lists. It need
    # not yet know which disjoint components an entire family will contain.
    for listed in powerset(OUT):
        for mandatory, optional in sectors(listed):
            forced = [x[0] for x in mandatory]
            v, m = one, 0
            for _, w, n in mandatory:
                v, m = mult(v, w), m+n
            for choice in powerset(range(len(optional))):
                intervals = forced + [optional[j][0] for j in choice]
                if not connected(intervals):
                    continue
                support = interval_union(intervals)
                if listed != {x for x in OUT if contains(support,x)}:
                    continue
                weight = v
                for j in choice:
                    weight = mult(weight, optional[j][1])
                p = expectation(weight, m + len(choice))
                catalog[support] += p
                count += 1
                if not any(optional[j][2] for j in choice):
                    broken[support] += p
    actual = assemble(catalog)
    wrong = assemble(broken)
    assert direct == actual and direct != wrong and direct > 0
    print(f"PASS  Exact component identity for {count} isolated lists, sum {direct}")
    print(f"      Masking the broad supports before assembly would give {wrong}")


ORDER = 4
PONE = [Fraction(1)] + [Fraction(0)] * ORDER


def poly_add(x, y):
    return [a+b for a,b in zip(x,y)]


def poly_mul(x, y):
    return [sum(x[j] * y[k-j] for j in range(k+1)) for k in range(ORDER+1)]


def poly_exp(x):
    assert x[0] == 0
    y = PONE[:]
    for n in range(1, ORDER + 1):
        y[n] = sum(k*x[k]*y[n-k] for k in range(1,n+1))/n
    return y


def hard_core(conf, exclude=()):
    y = [Fraction(0)] * (ORDER+1)
    for indices in powerset(range(len(conf))):
        if len(indices) > ORDER:
            continue
        if any(overlap(conf[i][0], conf[j][0]) for i,j in combinations(indices,2)):
            continue
        if any(overlap(conf[i][0], y) for i in indices for y in exclude):
            continue
        v = Fraction(1)
        for i in indices:
            v *= conf[i][1]
        y[len(indices)] += v
    return y


def connected_sign(supports):
    if not connected(supports):
        return 0
    edges = [(i,j) for i,j in combinations(range(len(supports)), 2)
             if overlap(supports[i],supports[j])]
    total = 0
    for selected in powerset(edges):
        reached = {0}
        while True:
            extension = {i for e in selected if reached.intersection(e) for i in e}
            if extension <= reached:
                break
            reached |= extension
        if len(reached) == len(supports):
            total += (-1)**len(selected)
    return total


def check_exclusion_corrections():
    # The regular label on [4,12] meets both mandatory supports, but neither
    # actual flag. Several correction copies may connect only to each other.
    mandatory = ((-5, 5), (11, 21))
    regular = (((-6,-3), Fraction(1,8)), ((3, 8), Fraction(1,10)),
               ((4, 12), Fraction(1,9)), ((9, 13), Fraction(1,11)),
               ((18,23), Fraction(1,5)), ((22,25), Fraction(1,7)))
    assert all(not contains(x, y) for x,_ in regular for y in OUT)
    logs = defaultdict(Fraction)
    for n in range(1, ORDER+1):
        for indices in product(range(len(regular)), repeat=n):
            supports = [regular[j][0] for j in indices]
            c = Fraction(connected_sign(supports), factorial(n))
            if c:
                for j in indices:
                    c *= regular[j][1]
                logs[n, interval_union(supports)] += c

    u = [Fraction(0)]*(ORDER+1)
    wrong_log = [Fraction(0)]*(ORDER+1)
    for (degree, support), coeff in logs.items():
        u[degree] += coeff
        wrong_log[degree] += coeff*(1-sum(overlap(support,s) for s in mandatory))
    full = poly_exp(u)
    assert full == hard_core(regular)
    actual = hard_core(regular, mandatory)
    assert poly_exp(wrong_log) != actual

    def catalog(selected):
        forced = [mandatory[i] for i in selected]
        choices = sorted((k, x, -v) for (k,x),v in logs.items()
                         if v and any(overlap(x,f) for f in forced))
        out = defaultdict(lambda:[Fraction(0)]*(ORDER+1))

        def add(start, copies, k, c):
            intervals = forced + [choices[i][1] for i in copies]
            if connected(intervals):
                support = interval_union(intervals)
                if {y for y in OUT if contains(support, y)} == {16*i for i in selected}:
                    out[support][k] += c
            for j in range(start, len(choices)):
                degree, _, value = choices[j]
                if degree+k > ORDER:
                    break
                add(j, copies+[j], k+degree, c*value/(1+copies.count(j)))

        add(0, [], 0, Fraction(1))
        return out

    left, right, both = catalog([0]), catalog([1]), catalog([0,1])
    restored = [Fraction(0)]*(ORDER+1)
    for p in both.values():
        restored = poly_add(restored,p)
    for x,p in left.items():
        for y,q in right.items():
            if not overlap(x,y):
                restored = poly_add(restored,poly_mul(p,q))
    assert poly_mul(full, restored) == actual
    print(f"PASS  Hard-core log and disjoint restoration through degree {ORDER}")
    print("      An extra copy per forbidden overlap fails already at first order")


def check_normalization():
    rng = np.random.default_rng(829)
    g, block_side, kappa = 0.08, 3, 1.2
    alpha = kappa/(block_side*g*g)
    link_raw = quad(lambda x: (2/pi)*np.sin(x)**2*np.exp(-alpha*(1-np.cos(x))),
                    0, pi, epsabs=1.e-14)[0]
    scalar_raw = quad(lambda r: 2*pi*pi*r**3*np.exp(-alpha*(r*r/2)), 0, np.inf)[0]
    frozen_raw = quad(lambda r: 2*pi*pi*r**3*np.exp(-max(0,r*r-1)), 0, np.inf)[0]
    assert_allclose(link_raw, 2*i1e(alpha)/alpha, rtol=1e-11)
    assert_allclose(scalar_raw, (2*pi/alpha)**2, rtol=1e-11)
    assert_allclose(frozen_raw, 2.5*pi*pi, rtol=1e-11)
    log_z_bl = 2*log(link_raw)+log(scalar_raw)
    sizes = [3,4,3,4,3,4]
    n = sum(sizes)
    pieces = [slice(sum(sizes[:i]),sum(sizes[:i+1])) for i in range(len(sizes))]
    identity = np.eye(n)
    noise_radius = 1.4
    p = {d:gammainc(d/2,noise_radius**2/2) for d in set(sizes)}
    haar0 = 1/(2*pi*pi)
    s = {d: (2*pi*g*g)**(d/2) * p[d] * (haar0 if d==3 else 1)
         for d in set(sizes)}
    trials = 0
    for b in [3,9,20]:
        for state in product((True,False),repeat=len(sizes)):
            active = np.repeat(state,sizes)
            base_rows = rng.normal(size=(2*n,n))/np.sqrt(2*n)
            full = base_rows.T @ base_rows
            rows = base_rows.copy()
            rows[:,~active] = 0
            A = rows.T @ rows + np.diag(~active)
            f = rng.normal(size=2*n)*.022
            j = rows.T @ f
            mu = 1.1*max(1, *np.linalg.eigvalsh(full), *np.linalg.eigvalsh(A))
            T = identity-A/mu
            T0 = identity-full/mu
            coeffs = np.array([comb(2*k,k)/4**k for k in range(b)])
            tail0 = sum(c*(1-1/mu)**k for k,c in enumerate(coeffs))/np.sqrt(mu)
            powers = [np.linalg.matrix_power(T,k) for k in range(b)]
            G = sum(powers)/mu
            u = -G @ j
            D = sum(v*c for v,c in zip(powers,coeffs))/(np.sqrt(mu)*tail0)
            deficit = identity-D@A@D
            Z = rng.normal(size=n)
            for sl in pieces:
                Z[sl] *= rng.uniform(0,noise_radius)/np.linalg.norm(Z[sl])
            a = u+g*(D@Z)
            a[~active] = 0
            direct = -.5*np.linalg.norm(rows@a+f)**2/(g*g)-log_z_bl
            direct += np.sum(active)*log(g)+np.linalg.slogdet(D[np.ix_(active,active)])[1]

            def trace_p(M):
                return -.5*n*log(mu) + .5*sum(
                    np.trace(np.linalg.matrix_power(M,k))/k for k in range(1,b))
            tr0, tr = trace_p(T0), trace_p(T)
            tail_t = -.5*sum(np.log1p(-np.linalg.eigvalsh(T)))
            tail_t -= .5*sum(np.trace(powers[k])/k for k in range(1,b))
            tail_deficit = .5*sum(np.log1p(-np.linalg.eigvalsh(deficit)))
            delta = tr-tr0+tail_t+tail_deficit
            assert_allclose(delta, np.linalg.slogdet(D)[1]-tr0, atol=8e-13)
            factored = sum(log(s[d]) for d in sizes)+tr0-log_z_bl+delta
            factored += -.5*np.linalg.norm(rows@u+f)**2/(g*g)
            factored -= Z@D@(A@u+j)/g
            factored += .5*(Z@deficit@Z)
            for d,sl,is_active in zip(sizes,pieces,state):
                if is_active:
                    direct += .5*(Z[sl]@Z[sl])+.5*d*log(2*pi)+log(p[d])
                    if d == 3:
                        ratio = np.sinc(np.linalg.norm(a[sl])/pi)**2
                        direct += log(haar0*ratio)
                        factored += log(ratio)
                else:
                    factored -= log(s[d])
                    if d == 4:
                        frozen = rng.normal(size=4)
                        physical = log(frozen_raw)+max(0,frozen@frozen-1)
                        direct += physical
                        factored += physical
            assert_allclose(direct, factored, atol=1e-12, rtol=1e-13)
            trials += 1
    print(f"PASS  Conditional densities, affine signs and determinant tails, {trials} masks")


def check_sparse_mask():
    # A central SU(2) cut on the periodic cube. Multiplication reduces to signs.
    n = 20
    u = np.ones((3,n,n,n), dtype=int)
    u[1,7:16,6,:] = -1
    bad = np.zeros((n,n,n), dtype=bool)
    for i,j in combinations(range(3),2):
        p = u[i]*np.roll(u[j],-1,axis=i)*np.roll(u[i],-1,axis=j)*u[j]
        expected = np.ones_like(p)
        if i == 0 and j == 1:
            expected[[6,15],6,:] = -1
        assert np.array_equal(p,expected)
        for di,dj in product((0,1),repeat=2):
            bad |= np.roll(p<0,(di,dj),axis=(i,j))
    boundary = set((i,j,3) for i,j in product(range(2,11),repeat=2)
                   if i in (2,10) or j in (2,10))
    assert not any(bad[x] for x in boundary)
    holonomy = np.prod(u[0,2:10,2,3])*np.prod(u[1,10,2:10,3])
    holonomy *= np.prod(u[0,2:10,10,3])*np.prod(u[1,2,2:10,3])
    assert holonomy == -1
    print("PASS  All perimeter tests can pass while the Wilson loop equals -1")


if __name__ == "__main__":
    check_component_identity()
    check_exclusion_corrections()
    check_normalization()
    check_sparse_mask()
