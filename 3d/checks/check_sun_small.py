"""Finite diagnostics for sun_small.tex. Python 3 + NumPy + SciPy.

Test the circle-pinned tree determinant with independent Fourier, gradient
and direct matrix constructions. The script uses the bare metric and
a nontrivial smooth constant color-free metric, and checks exact volume
powers by exhaustive induction in a finite range of ranks.
"""
from fractions import Fraction
from itertools import combinations, product

import numpy as np
from numpy.testing import assert_allclose
from scipy.sparse import csr_matrix, hstack, vstack, eye, diags
from scipy.sparse.linalg import splu


def logdet(A):
    # Absolute determinant, using all LU pivots.
    lu = splu(csr_matrix(A).tocsc())
    assert np.min(abs(lu.U.diagonal())) > 1.e-10
    return np.log(abs(lu.U.diagonal())).sum()


def twist_data(periods, phase):
    # Site-major within each spatial component, one complex color.
    sites = list(product(*map(range, periods)))
    index = {z: i for i, z in enumerate(sites)}
    count = len(sites)
    divs = []
    identity = eye(count, format='csr')
    tree = []
    circle = np.zeros((3, 3*count), dtype=complex)
    pins = []
    for i in range(3):
        shift = []
        vals = []
        for k, z in enumerate(sites):
            w = list(z)
            wrap = z[i]+1 == periods[i]
            w[i] = (z[i]+1) % periods[i]
            shift.append(index[tuple(w)])
            vals.append(np.exp(1j*phase[i]) if wrap else 1.)
            if not wrap and not any(z[i+1:]):
                tree.append(i*count+k)
            if not any(z[:i]+z[i+1:]):
                circle[i, i*count+k] = 1.
                if wrap:
                    pins.append(i*count+k)
        divs.append(csr_matrix((vals, (np.arange(count), shift)),
                              shape=identity.shape)-identity)
    assert len(tree) == count-1 and len(pins) == 3
    d = vstack(divs, format="csr")
    rows = []
    for i, j in combinations(range(3), 2):
        cols = [0*identity]*3
        cols[i], cols[j] = -divs[j], divs[i]
        rows.append(hstack(cols, format="csr"))
    curl = vstack(rows, format="csr")
    circ = csr_matrix(circle)
    I = eye(3*count, format='csr')
    free = sorted(set(range(3*count))-set(tree+pins))
    assert len(free) == 2*count-2
    return d, curl, circ, I[:, pins], I[:, free]


def fourier(periods, phase, metric):
    # Direct sums at the twisted lattice momenta. Remove one color zero mode.
    k = np.asarray(list(product(*map(range, periods))))
    q = np.exp(1j*(2*np.pi*k+phase)/periods)-1
    lap = (abs(q)**2).sum(axis=1)
    curl = np.zeros((len(k), 3, 3), complex)
    for j, (i1, i2) in enumerate(combinations(range(3), 2)):
        curl[:, j, i2], curl[:, j, i1] = q[:, i1], -q[:, i2]
    A = curl.conj().swapaxes(-1, -2) @ np.diag(metric) @ curl
    A += q[..., :, None]*q.conj()[..., None, :]
    return np.linalg.slogdet(A[1:])[1].sum()-2*np.log(lap[1:]).sum(), A, lap


def check_twist(periods, phase, metric):
    d, curl, N, W, S = twist_data(periods, phase)
    P = d[:, 1:]
    assert_allclose((curl @ d).toarray(), 0., atol=1e-13)
    assert_allclose((N @ P).toarray(), 0., atol=1e-13)
    assert_allclose((N @ W).toarray(), np.eye(3))
    assert_allclose((N @ S).toarray(), 0.)
    assert_allclose(logdet(hstack([P, W, S], format="csr")), 0., atol=1e-11)

    V = np.prod(periods)
    Q = curl.getH() @ diags(np.repeat(metric, V)) @ curl
    Qsl = S.getH() @ Q @ S
    assert_allclose((Q @ P).toarray(), 0., atol=1e-13)
    A = Q+P @ P.getH()+N.getH() @ N
    D0 = P.getH() @ P
    rhs = (S.getH() @ Q @ W).toarray()
    R = (W.getH() @ Q @ W).toarray()-rhs.conj().T @ splu(Qsl.tocsc()).solve(rhs)
    assert np.linalg.eigvalsh(R).min() > -1.e-11
    assert_allclose(logdet(A), 2*logdet(D0)+logdet(Qsl)+logdet(np.eye(3)+R),
                    atol=1.e-11)

    free, symbol, lap = fourier(periods, phase, metric)
    if max(periods) <= 6:
        vals = np.linalg.eigvalsh((Q+d @ d.getH()).toarray())
        assert_allclose(vals, np.sort(np.linalg.eigvalsh(symbol).ravel()), atol=2.e-12)
        assert_allclose(np.linalg.eigvalsh((d.getH() @ d).toarray()), np.sort(lap),
                        atol=2.e-12)
    return logdet(Qsl), free


def check_det():
    for shape in ((3, 5, 6), (4, 4, 4), (5, 5, 5), (6, 6, 6), (8, 8, 8)):
        for metric in ([1., 1., 1.], [.22, 1.1, 1.7]):
            deltas = []
            for phase in ([0., 0., 0.], [1.e-12, -2.e-13, 3.e-14],
                          [np.pi, -np.pi, 0.], [.45, -1.6, 1.99]):
                p, q = check_twist(shape, phase, metric)
                deltas.append(p-q)
            assert_allclose(deltas[0], deltas[1], atol=5.e-10)
            print(f'PASS  {shape} metric {metric}, log determinant offsets '
                  f'{np.round(deltas, 5)}')


def check_powers():
    for p in range(2, 61):
        m = lambda k: k*k-1
        beta = lambda k: min(2*k*(k-1), Fraction(3*m(k), 2))
        expect = max(p-1, Fraction(m(p), 4))
        assert m(p)-beta(p)/2 == expect
        for a in range(1, p):
            b = p-a
            assert m(p) == m(a)+m(b)+2*a*b+1
            power = 4*a*b+beta(a)+beta(b)
            dyad = 3*m(p)-2*power
            if p == 2:
                assert dyad == 1
            elif p == 3:
                assert dyad == 0
            else:
                assert dyad < 0
    print("PASS  all spectral split powers for SU(2) through SU(60)")


if __name__ == '__main__':
    check_powers()
    check_det()
