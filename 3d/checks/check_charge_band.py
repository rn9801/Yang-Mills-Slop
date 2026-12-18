"""Gauge-covariant columns, positive determinant spectrum and Gaussian moments."""
from itertools import combinations, permutations
from math import factorial, prod
import numpy as np
from scipy.linalg import expm

rng = np.random.default_rng(29173)


def special_unitary(q):
    z = rng.normal(size=(q, q)) + 1j*rng.normal(size=(q, q))
    u, _ = np.linalg.qr(z)
    u[:, 0] /= np.linalg.det(u)
    return u


def column_check(q):
    d, e = q - 1, np.eye(q, dtype=complex)[:, 0]
    phase = np.exp(.37j)
    U = special_unitary(q)
    Y = rng.standard_normal((d, d)) + 1j*rng.standard_normal((d, d))
    eps = .0001
    columns, transformed = [e], [phase*U@e]
    for y in Y.T:
        b = np.zeros((q, q), complex)
        b[1:, 0], b[0, 1:] = y, -y.conj()
        v = np.eye(q, dtype=complex)
        v[1:, 1:] = special_unitary(d)
        link = expm(eps*b)@v
        col = (link@e - e*np.vdot(e, link@e))/eps
        X, Z = special_unitary(q), special_unitary(q)
        src, end = phase*X@e, phase*Z@e
        moved = (X@link@Z.conj().T)@end
        rotated = U@X.conj().T@(moved - src*np.vdot(src, moved))/eps
        columns.append(col)
        transformed.append(rotated)
        assert np.linalg.norm(col[1:] - y) < 1.e-6
    z = np.linalg.det(np.column_stack(columns))
    z1 = np.linalg.det(np.column_stack(transformed))
    np.testing.assert_allclose(z1, phase**q*z, rtol=1e-9)
    np.testing.assert_allclose(z, np.linalg.det(Y), rtol=1e-6)
    print("PASS  transported determinant, charge and linearization at rank", q)


def gram_check(d):
    # A discrete momentum measure avoids quadrature error.
    p = np.linspace(-1.8, 2.2, 11)
    energies = np.sqrt(1 + p*p)
    beta = np.exp(-2*energies)/len(p)
    A = np.exp(1j*np.outer(p, np.arange(1, d+1)))
    for time in (0., .2, 1.3, 3.):
        weight = beta*np.exp(-time*energies)
        direct = np.linalg.det(A.conj().T @ (A*weight[:, None]))
        total = 0.
        for subset in combinations(range(len(p)), d):
            vandermonde = prod(abs(np.exp(1j*p[i])-np.exp(1j*p[j]))**2
                               for i, j in combinations(subset, 2))
            total += vandermonde*np.prod(weight[list(subset)])
        np.testing.assert_allclose(direct, total, rtol=1.e-10)
    print("PASS  positive spectral sum for", d, "columns")


def multiplicity(d, k):
    # Independent complex Gaussians have E[|z|^(2a)] = a!.
    coeff = {(0,)*(d*d): 1}
    for _ in range(k):
        expanded = {}
        for p in permutations(range(d)):
            inv = sum(i > j for a, i in enumerate(p) for j in p[a+1:])
            slots = [i*d+j for i, j in enumerate(p)]
            for word, n in coeff.items():
                w = list(word)
                for i in slots:
                    w[i] += 1
                w = tuple(w)
                expanded[w] = expanded.get(w, 0) + n*(-1)**inv
        coeff = expanded
    direct = sum(n*n*prod(factorial(a) for a in word) for word, n in coeff.items())
    expected = prod(factorial(i+k-1)//factorial(i-1) for i in range(1, d+1))
    assert direct == expected
    print(f"PASS  Gaussian determinant d={d}, k={k}, moment={direct}")


if __name__ == "__main__":
    for d in (2, 3, 4):
        column_check(d+1)
        gram_check(d)
        for k in (1, 2, 3):
            multiplicity(d, k)
