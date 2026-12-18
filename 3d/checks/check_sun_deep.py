"""Finite diagnostics for sun_heavy and sun_deep. Python 3 + NumPy + SciPy.

The random rough matrices here test exact finite chart and gluing identities.
These checks do not sample a Wilson-Higgs measure or test any spectral bound.
"""
from itertools import combinations, product

import numpy as np
from numpy.testing import assert_allclose
from scipy.linalg import expm, expm_frechet


RNG = np.random.default_rng(271828182)


def complex_normal(shape):
    return RNG.standard_normal(shape) + 1j * RNG.standard_normal(shape)


def star(A):
    return A.conj().swapaxes(-1, -2)


def su(q, shape=()):
    U = np.linalg.qr(complex_normal(shape + (q, q)))[0]
    return U * np.exp(-1j*np.angle(np.linalg.det(U))/q)[..., None, None]


def skew(A):
    B = (A-star(A))/2
    q = A.shape[-1]
    return B - np.eye(q)*np.trace(B, axis1=-2, axis2=-1)[..., None, None]/q


def norm(B):
    return np.linalg.norm(B, axis=(-1, -2))/np.sqrt(2.)


def embed(V):
    q = V.shape[-1]+1
    W = np.zeros(V.shape[:-2]+(q, q), dtype=complex)
    W[..., 0, 0] = 1.
    W[..., 1:, 1:] = V
    return W


def m_basis(q):
    out = []
    a = np.sqrt(2.*(q-1)/q)
    out.append(1j * np.diag([a]+[-a/(q-1)]*(q-1)))
    for j in range(1, q):
        for b in (1., 1j):
            M = np.zeros((q, q), complex)
            M[j, 0], M[0, j] = b, -np.conjugate(b)
            out.append(M)
    return np.array(out)


def check_chart():
    for q in (3, 4, 7):
        basis = m_basis(q)
        linear = basis.reshape(len(basis), -1)
        assert_allclose((linear @ star(linear)).real/2, np.eye(2*q-1), atol=1e-14)
        c = RNG.standard_normal(len(basis))
        B = .11*(c @ linear).reshape((q, q))
        V = embed(su(q-1))
        U = expm(B) @ V
        M = -star(V) @ B @ V
        assert_allclose(star(U), expm(M) @ star(V), atol=1e-14)
        assert_allclose(star(B), -B, atol=1e-14)
        e = np.eye(q)[0]
        r, u, v = .4, .02, -.03
        lhs = np.linalg.norm(U @ ((r+v)*e) - (r+u)*e)**2
        rhs = (u-v)**2+(r+u)*(r+v)*np.linalg.norm((U-np.eye(q)) @ e)**2
        assert_allclose(lhs, rhs, atol=1e-14)

        def chart_jac(X):
            tangent = np.array([expm_frechet(X, A, compute_expm=False) @ e
                                for A in basis])
            return np.sqrt(np.linalg.det((tangent @ star(tangent)).real))

        assert_allclose(chart_jac(B), chart_jac(M), atol=1e-13)
        assert_allclose(chart_jac(B), chart_jac(-B), atol=1e-13)
        assert_allclose(chart_jac(np.zeros_like(B)),
                        np.sqrt(2*(q-1)/q), atol=1e-13)
        A = skew(complex_normal((q-1, q-1)))/q
        sizes = []
        for t in (.08, .04, .02):
            small = expm(t*A)
            full = embed(small)
            h = np.zeros_like(full)
            h[1:, 1:] = skew(small)
            diff = skew(full) - h
            assert_allclose(star(V) @ diff @ V, diff, atol=1e-13)
            assert_allclose(norm(full-np.eye(q)), norm(small-np.eye(q-1)))
            assert_allclose(norm(skew(full))**2,
                            norm(h)**2+norm(diff)**2, atol=2e-15)
            sizes.append(norm(diff))
        if q == 3:
            assert np.max(sizes) < 1.e-13
        else:
            assert_allclose(np.array(sizes[:-1])/np.array(sizes[1:]),
                            8., rtol=2.e-3)
    print('PASS  coset inversion, radial bond identity, Jacobian, cubic diagonal split')


def site_grid(n):
    return np.moveaxis(np.indices((n,)*3), 0, -1)


def fields(n, q):
    return complex_normal((n, n, n, q)), su(q, (n, n, n, 3))


def choose(A, sites):
    return A[tuple(np.moveaxis(sites, -1, 0))]


def plaquettes(U, i, j):
    return (U[..., i, :, :] @ np.roll(U[..., j, :, :], -1, axis=i)
            @ star(np.roll(U[..., i, :, :], -1, axis=j)) @ star(U[..., j, :, :]))


def gradient(h, U, i):
    return ((U[..., i, :, :] @ np.roll(h, -1, axis=i)[..., None])[..., 0] - h)


def copies(h, U, repetitions):
    n, q = h.shape[0], h.shape[-1]
    coords = site_grid(n)
    center = np.all((coords > 0) & (coords < n-1), axis=-1)
    out = {}
    for index in product(range(repetitions), repeat=3):
        h0, U0 = fields(n, q)
        h0[~center] = h[~center]
        U0[~center] = U[~center]
        out[index] = (h0, U0)
    return out


def check_mirror(n, q):
    h, U = fields(n, q)
    full_h, full_U = fields(2*n, q)
    full_x = site_grid(2*n)
    data = copies(h, U, 2)
    expected_lengths = []
    expected_bonds = []
    local_x = site_grid(n)
    for index, (h0, v0) in data.items():
        s = tuple(slice(i*n, (i+1)*n) for i in index)
        flipped = np.array(index).astype(bool)
        x = np.where(flipped, n-1-local_x, local_x)
        full_h[s] = choose(h0, x)
        for i in range(3):
            y = x.copy()
            if index[i]:
                y[..., i] -= 1
                W = star(choose(v0, y)[..., i, :, :])
            else:
                W = choose(v0, y)[..., i, :, :]
            W[local_x[..., i] == n-1] = np.eye(q)
            full_U[s][..., i, :, :] = W
            expected_bonds.extend(np.linalg.norm(gradient(h0, v0, i), axis=-1)[
                local_x[..., i] != n-1])
        for i, j in combinations(range(3), 2):
            P = plaquettes(v0, i, j)
            inside = (local_x[..., i] != n-1) & (local_x[..., j] != n-1)
            expected_lengths.extend(norm(P-np.eye(q))[inside])

    actual = []
    bonds = []
    for i in range(3):
        val = np.linalg.norm(gradient(full_h, full_U, i), axis=-1)
        cross = full_x[..., i] % n == n-1
        assert_allclose(val[cross], 0., atol=1e-12)
        bonds.extend(val[~cross])
    for i, j in combinations(range(3), 2):
        lengths = norm(plaquettes(full_U, i, j)-np.eye(q))
        cross = (full_x[..., i] % n == n-1) | (full_x[..., j] % n == n-1)
        assert_allclose(lengths[cross], 0., atol=1e-12)
        actual.extend(lengths[~cross])
    assert_allclose(np.sort(actual), np.sort(expected_lengths), atol=1.e-11)
    assert_allclose(np.sort(bonds), np.sort(expected_bonds), atol=1.e-11)
    print(f'PASS  SU({q}), open {n}^3 cubes glued to periodic {(2*n)}^3 by reflection')


def check_pullback(n, T, q):
    h, U = fields(n, q)
    grid = site_grid(T)
    k = T//n
    folded = np.where(grid < k*n, grid % n, 0)
    base_h, base_U = choose(h, folded), choose(U, folded)
    for i in range(3):
        base_U[..., i, :, :][grid[..., i] >= k*n] = np.eye(q)
        diff = gradient(base_h, base_U, i)
        expected = choose(gradient(h, U, i), folded)
        expected[grid[..., i] >= k*n] = 0.
        assert_allclose(diff, expected, atol=1.e-12)
    for i, j in combinations(range(3), 2):
        collapsed = (grid[..., i] >= k*n) | (grid[..., j] >= k*n)
        P = choose(plaquettes(U, i, j), folded)
        P[collapsed] = np.eye(q)
        assert_allclose(plaquettes(base_U, i, j), P, atol=1.e-12)

    full_h, full_U = base_h.copy(), base_U.copy()
    data = copies(h, U, k)
    for idx, (h0, v0) in data.items():
        sl = tuple(slice(i*n, (i+1)*n) for i in idx)
        full_h[sl], full_U[sl] = h0, v0
    for i in range(3):
        expected = gradient(base_h, base_U, i)
        for idx, (h0, v0) in data.items():
            sl = tuple(slice(z*n, (z+1)*n) for z in idx)
            expected[sl] = gradient(h0, v0, i)
        assert_allclose(gradient(full_h, full_U, i), expected, atol=1e-12)
    for i, j in combinations(range(3), 2):
        expected = plaquettes(base_U, i, j)
        for idx, (h0, v0) in data.items():
            sl = tuple(slice(z*n, (z+1)*n) for z in idx)
            expected[sl] = plaquettes(v0, i, j)
        assert_allclose(plaquettes(full_U, i, j), expected, atol=1e-12)
    print(f'PASS  periodic {n}^3 collars and {T % n} leftover layers in {T}^3')


def check_grids():
    for L in [3, 5, 7]:
        for depth in range(4):
            B = L**depth
            A = 6*B
            for level in range(depth+1):
                step = L**level
                x = (step-1)//2 + np.arange(2*A//step)*step
                assert_allclose(x[::-1], 2*A-1-x)
                assert ((B-1)//2-(step-1)//2) % step == 0
    print("PASS  all nested odd grids and half-integer mirror planes")


def check_saturation():
    # Exact covariance of l(1-exp(-|Z|^2/l)) with paired isotropic colors.
    for q in (3, 4, 7):
        m = q*(q-2)
        A, B = .2, .08
        for s in (4., 5., 8., 10.):
            b = B/s**3
            values = []
            for ell in (100, 1000, 10000):
                a = (1+2*A/ell)
                delta = -m/2 * np.log1p(-(2*b/(ell*a))**2)
                cov = ell**2*a**(-m)*np.expm1(delta)
                values.append(cov/(2*m*b*b))
            assert np.all(np.diff(values)>0)
            assert_allclose(values[-1], 1., rtol=.003)
    print("PASS  bounded Gaussian quadratic covariance tends to 2m b^2")


if __name__ == "__main__":
    check_chart()
    for q in (3, 4):
        check_mirror(4, q)
    for T in (8, 9, 10, 11, 13):
        check_pullback(4, T, 3)
    check_grids()
    check_saturation()
