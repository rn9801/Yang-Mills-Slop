"""Finite momentum-fiber checks of the 3D free blocking formulas.

Python 3 + NumPy only. Coordinates include the passive scalar index 4.
The SVD on a finite fiber only verifies identities. Analytic continuation
and all uniform estimates are mathematical questions.
"""
from itertools import combinations
import numpy as np
from numpy.testing import assert_allclose


def adjoint(a):
    return a.conj().T


def wedge(q, r):
    src = tuple(combinations(range(4), r))
    out = tuple(combinations(range(4), r+1))
    a = np.zeros((len(out), len(src)), dtype=complex)
    for i, face in enumerate(out):
        for j, edge in enumerate(face):
            a[i, src.index(face[:j]+face[j+1:])] = (-1)**j*q[edge]
    return a


def filters(p, m, j):
    l = np.indices((m, m, m)).reshape(3, -1).T - m//2
    k = (p[None, :] + 2*np.pi*l)/m
    ratio = np.sinc(m*k/(2*np.pi))/np.sinc(k/(2*np.pi))
    b = ratio.prod(axis=1)**j
    e = m*np.exp(0.5j*(m-1)*k)*ratio
    e = np.column_stack([e, np.full(len(k), m)])
    return k, b, e


def covariance(p, length, j, kap, depth):
    # Closed cumulative formula, independent of the one-step update.
    total = np.zeros(4)
    for i in range(depth+1):
        k, b, e = filters(p, length**i, j)
        f = np.abs(e*b[:, None])**2
        den = 4*(np.sin(k/2)**2).sum(axis=1) if i == depth else kap
        total += ((f.T/den).sum(axis=1))/(length**i)**4
    return np.diag(total)


def spectral_root(a):
    w, v = np.linalg.eigh(a)
    if min(w) < -1e-7:
        raise ArithmeticError(f"negative eigenvalue {min(w)}")
    return (v*np.sqrt(np.clip(w, 0, np.inf)) @ adjoint(v))


class Level:
    def __init__(self, p, length, j, kap, depth, sig):
        self.q = q = np.r_[np.expm1(1j*p), 0]
        self.d, self.d2 = wedge(q, 1), wedge(q, 2)
        self.g = covariance(p, length, j, kap, depth)
        self.rho = (q.conj() @ np.linalg.solve(self.g, q)).real
        diag = self.g.diagonal()
        self.h = np.diag([1/(self.rho*diag[i]*diag[k])
                          for i, k in combinations(range(4), 2)])
        self.k = adjoint(self.d) @ self.h @ self.d
        invh = np.linalg.inv(self.h)
        self.thi = invh + (sig if depth > 0 else 0) * (
                    invh @ adjoint(self.d2) @ self.d2 @ invh)
        self.th = np.linalg.inv(self.thi)
        # Any strictly positive splitting of the finite matrix suffices here.
        cd = 0.5*min(np.linalg.eigvalsh(self.th)) if depth else 1
        self.js = np.vstack([np.sqrt(cd)*np.eye(6),
                             spectral_root(self.th-cd*np.eye(6))])


def check_step(p, length, depth=0, j=6, kap=3.0, sig=10.0):
    """Compute both polarizations and scalar in every alias of one step."""
    p = np.asarray(p)
    out = Level(p, length, j, kap, depth+1, sig)
    k, b, e = filters(p, length, j)
    ins = [Level(x, length, j, kap, depth, sig) for x in k]
    proj = out.h @ out.d @ out.g @ adjoint(out.d)
    lam = out.q.conj() @ np.linalg.inv(out.g)/out.rho
    sw = sum(bi**2 * val.g[3, 3] for bi, val in zip(b, ins))
    response = np.zeros((4, 4), complex)
    noise_response = adjoint(out.d) @ adjoint(out.js)/np.sqrt(kap)
    gram = adjoint(noise_response) @ noise_response
    deficit = out.thi - out.d @ adjoint(out.d)/kap
    stat = out.k @ out.k/kap
    for bi, ei, val in zip(b, e, ins):
        f1 = bi*np.diag(ei)
        f2 = bi*np.diag([ei[i]*ei[l] for i, l in combinations(range(4), 2)])
        a = ((val.g @ adjoint(f1) @ out.k)/length**4 +
             (bi*val.g[3, 3]/sw)*np.outer(val.q, lam))
        response += f1 @ a
        stat += length**4 * adjoint(a) @ val.k @ a
        y = bi**2 * out.rho/val.rho/length**4
        t = ((val.h @ val.d @ val.g @ adjoint(f1) @ adjoint(out.d)
              + y*adjoint(f2) @ (np.eye(6)-proj))/length**4)
        m = np.sqrt(length)*val.js @ val.thi @ t @ adjoint(out.js)
        gram += length**3*adjoint(m) @ m
        deficit -= length**4*adjoint(t) @ val.thi @ t
        assert_allclose(length**4*val.k @ a, adjoint(f1) @ out.k,
                        atol=2e-9, rtol=3e-9)
        assert_allclose(adjoint(val.d) @ t*length**4,
                        adjoint(f1) @ adjoint(out.d), atol=3e-9)
        assert_allclose(t @ out.h @ out.d, val.h @ val.d @ a, atol=3e-9)
        assert_allclose(m @ out.js @ out.d/np.sqrt(length),
                        val.js @ val.d @ a, atol=3e-9)
        assert_allclose(adjoint(m) @ val.js @ val.d*length**3,
                        out.js @ out.d @ f1/np.sqrt(length), atol=3e-9)
    assert_allclose(response, np.eye(4)-out.k/kap, atol=3e-9)
    assert_allclose(stat, out.k, atol=3e-9)
    # Check a fiberwise version of the complementary square.
    rem = out.th @ deficit @ out.th
    pinv = np.linalg.pinv(out.d2)
    comp = adjoint(pinv) @ rem @ pinv
    row = np.vstack([np.eye(12)-out.js @ out.thi @ adjoint(out.js),
                     spectral_root(comp) @ out.d2 @ out.thi @ adjoint(out.js)])
    assert_allclose(gram+adjoint(row) @ row, np.eye(12), atol=5e-8)
    assert_allclose(row @ out.js @ out.d, 0, atol=5e-8)


if __name__ == "__main__":
    for p in ([0.07, -0.03, 0.05], [2, -1, 2.9], [0, np.pi, 0]):
        for length, depth in [(3, 0), (3, 1), (3, 2), (5, 1), (7, 0)]:
            check_step(p, length, depth)
            print("PASS  p =", p, "L =", length, "input depth =", depth)
