"""Small finite checks for the three-dimensional gas chapter.

These exercise finite identities only. No finite calculation proves
uniform infinite-volume bounds, convergence or a spectral gap.
"""
from itertools import combinations
from math import erf, pi
import cmath

import numpy as np
from numpy.testing import assert_allclose

rng = np.random.default_rng(34082457)


def polynomial_change(A, mu, b):
    eye = np.eye(len(A))
    T = eye - A / mu
    Tp = eye
    G = np.zeros_like(A)
    D = np.zeros_like(A)
    db1 = 0.0
    coef = 1.0
    log = -0.5 * np.log(mu) * eye
    for k in range(b):
        G += Tp / mu
        D += coef / mu**0.5 * Tp
        db1 += coef / mu**0.5 * (1 - 1 / mu)**k
        if k > 0:
            log += Tp / (2 * k)
        Tp = T @ Tp
        coef *= (2 * k + 1) / (2 * k + 2)
    return G, D / db1, T, log


def affine_checks():
    dims = np.array([3, 4, 3, 4, 4, 3])
    active = np.array([1, 0, 1, 1, 0, 1], bool)
    mask = np.repeat(active, dims)
    n = mask.size
    L = rng.normal(size=(n + 7, n)) / n**0.5
    L[:, ~mask] = 0.0
    A = L.T @ L + np.diag((~mask).astype(float))
    f = rng.normal(size=len(L)) / 5
    j = L.T @ f
    mu = np.linalg.eigvalsh(A).max() * 1.2
    b = 18
    G, D, T, log_short = polynomial_change(A, mu, b)
    u = -G @ j
    assert_allclose(D[~mask], np.eye(n)[~mask], atol=3e-14)
    # Resolve both determinant tails into blocks of length b.
    R = np.eye(n) - D @ A @ D
    Q = np.linalg.matrix_power(T, b)
    assert np.linalg.norm(Q, 2) < 0.8 and np.linalg.norm(R, 2) < 0.8
    logdet = np.trace(log_short)
    logdet_direct = np.linalg.slogdet(D)[1]
    assert abs(logdet - logdet_direct) > 1e-5
    tailT = np.eye(n)
    tailR = np.eye(n)
    for m in range(1, 300):
        tailT = tailT @ Q
        tailR = tailR @ R
        logdet -= np.trace(tailR) / (2 * m)
        step = tailT
        for k in range(b):
            logdet += np.trace(step) / (2 * (m * b + k))
            step = step @ T
    assert_allclose(logdet, logdet_direct, atol=5e-13, rtol=1e-13)
    g = 0.2
    h = 2.7
    p = {
        3: erf(h / 2**0.5) - (2 / pi)**0.5 * h * np.exp(-h**2 / 2),
        4: 1 - np.exp(-h**2 / 2) * (1 + h**2 / 2),
    }
    log_s = {d: 0.5 * d * np.log(2 * pi * g**2) + np.log(p[d]) for d in p}
    block_constant = sum(log_s[d] for d in dims) - sum(log_s[d] for d in dims[~active])
    nact = mask.sum()
    for _ in range(20):
        Z = rng.uniform(-1, 1, size=n)
        a = u + g * D @ Z
        a[~mask] = 0.0
        lhs = (-np.linalg.norm(L @ a + f)**2 / (2 * g**2)
               + np.linalg.slogdet(D[np.ix_(mask, mask)])[1]
               + nact * np.log(g))
        log_density = (-np.linalg.norm(Z[mask])**2 / 2 - nact / 2 * np.log(2 * pi)
                       - sum(np.log(p[d]) for d in dims[active]))
        rhs = (block_constant + logdet + log_density
               - np.linalg.norm(L @ u + f)**2 / (2 * g**2)
               - Z @ D @ (A @ u + j) / g + 0.5 * Z @ R @ Z)
        assert_allclose(lhs, rhs, atol=2e-12, rtol=2e-14)
    print("PASS  affine squares, inactive variables, determinant lists and radial normalization")


def potential_checks():
    # One spatial dimension tests reflection about a coarse root.
    L, ncoarse = 3, 11
    n = L * ncoarse
    copy = np.zeros((n, ncoarse))
    Q = np.zeros((ncoarse, n))
    for y in range(ncoarse):
        for k in (-1, 0, 1):
            copy[(L * y + k) % n, y] = 1 / L
            Q[y, (L * y + k) % n] = 1.0
    smooth = sum(np.roll(np.eye(n), k, axis=1) for k in (-1, 0, 1)) / L
    Q = Q @ np.linalg.matrix_power(smooth, 5)
    d = np.roll(np.eye(n), 1, axis=1) - np.eye(n)
    rows = np.vstack((d, -Q))
    A = rows.T @ rows
    stationary = np.linalg.solve(A, Q.T)
    G, _, _, _ = polynomial_change(A, 1.2 * np.linalg.eigvalsh(A).max(), 9)
    f = rows @ (copy - stationary)
    shift = copy - G @ rows.T @ f
    assert_allclose(shift @ np.ones(ncoarse), np.ones(n) / L, atol=5e-14)
    y = np.arange(ncoarse)
    odd = (y + ncoarse // 2) % ncoarse - ncoarse // 2
    step = shift @ odd
    assert_allclose(step[(-np.arange(n)) % n], -step, atol=1e-13)
    h = rng.normal(size=4)
    k = rng.normal(size=4)
    rho = 0.3
    switch = [0, 1, n - 1]
    base = shift @ np.tile(h, (ncoarse, 1))
    variation = np.outer(step, k)
    W = np.einsum("ij,ij->i", base, base) - rho
    dW = 2 * np.einsum("ij,ij->i", base, variation)
    coarseW = h @ h - L**2 * rho
    assert_allclose(W[switch], coarseW / L**2, atol=5e-14)
    assert_allclose(coarseW / L * L**2 * dW[switch].mean(), 0, atol=5e-14)
    assert np.max(np.abs(dW[switch])) > 1e-4
    print("PASS  centered scalar response and local potential mismatch at constant fields")


def subsets(seq):
    seq = tuple(seq)
    for size in range(len(seq) + 1):
        yield from combinations(seq, size)


def disjoint(labels, support):
    return (len(set().union(*(support[i] for i in labels)))
            == sum(len(support[i]) for i in labels))


def connected(labels, support):
    if not labels:
        return False
    seen = {labels[0]}
    for _ in labels:
        seen |= {x for x in labels if any(support[x] & support[y] for y in seen)}
    return len(seen) == len(labels)


def product(seq):
    p = 1 + 0j
    for z in seq:
        p *= z
    return p



def exclusion_check():
    flags = {0, 4}
    regular = [{1}, {2}, {2}, {1, 2}, {2, 3}, {1, 3}]
    forced = [{0}, {0, 1}, {3, 4}, {4}, {0, 2, 4}, {4, 2}, {0, 2}]
    U = range(len(regular))
    V = range(len(forced))
    R = [S for S in subsets(U) if disjoint(S, regular)]
    F = [S for S in subsets(V) if S and disjoint(S, forced)]
    for _ in range(5):
        u = (rng.normal(size=len(regular)) + 1j * rng.normal(size=len(regular))) / 50
        v = (rng.normal(size=len(forced)) + 1j * rng.normal(size=len(forced))) / 30

        def regular_value(E):
            return sum(product(u[i] for i in S) for S in R if set(S) <= E)

        direct = 0j
        for J in F:
            Y = set().union(*(forced[j] for j in J))
            if Y >= flags:
                direct += product(v[j] for j in J) * regular_value(
                    {i for i in U if Y.isdisjoint(regular[i])})
        # Exact Möbius inversion combines all repetitions in the regular log.
        by_labels = {}
        by_support = {}
        for E in subsets(U):
            if not E:
                continue
            value = cmath.log(regular_value(set(E))) - sum(
                by_labels[subs] for subs in subsets(E) if subs and subs != E)
            by_labels[E] = value
            if not connected(E, regular):
                assert_allclose(value, 0, atol=1e-14)
            X = frozenset().union(*(regular[i] for i in E))
            by_support[X] = by_support.get(X, 0) + value
        free_log = sum(by_support.values())
        assert_allclose(cmath.exp(free_log), regular_value(set(U)), atol=1e-14)
        # Expand each omitted-support correction once via exp(-w)-1.
        combined = {}
        bridge_count = 0
        excluded = {X: cmath.exp(-value) - 1 for X, value in by_support.items()}
        for J in F:
            Y = frozenset().union(*(forced[j] for j in J))
            candidates = [X for X in by_support if X & Y]
            for B in subsets(candidates):
                supports = [forced[j] for j in J] + list(B)
                if not connected(tuple(range(len(supports))), supports):
                    continue
                X = Y.union(*B)
                bridge_count += int(len(J) == 2 and bool(B))
                value = product(v[j] for j in J) * product(excluded[W] for W in B)
                combined[X] = combined.get(X, 0) + value
        assert bridge_count > 0
        # At most two labels can be disjoint, since each contains a flag.
        reconstructed = sum(w for X, w in combined.items() if X >= flags)
        reconstructed += sum(combined[x] * combined[y] for x, y in combinations(combined, 2)
                             if not (x & y) and (x | y) >= flags)
        assert_allclose(cmath.exp(free_log) * reconstructed, direct,
                        atol=3e-15, rtol=5e-14)
    print("PASS  exact flag coverage and regrouping with shared exclusion corrections")


if __name__ == "__main__":
    affine_checks()
    potential_checks()
    exclusion_check()
