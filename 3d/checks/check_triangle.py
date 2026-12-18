"""Finite checks for the triangle and Wick arguments. Python 3, NumPy and SciPy.

The quadrature samples the interior saddle, so it checks its leading
coefficients separately from all source-ball and exterior estimates.
No theorem about uniformity in candidate representations is inferred
from the finite degree or mass samples.
"""
from itertools import product
from math import pi, sqrt

import numpy as np
from numpy.testing import assert_allclose
from scipy.linalg import null_space


NORMALS = np.array([[sqrt(3)/2, 0, -.5], [-sqrt(3)/2, 0, -.5], [0, 0, 1]])
POL = np.array([[0., 1., 0.], [0., 1., 0.], [1., 0., 0.]])
PAIRS = [(0, 1), (0, 2), (1, 2)]
CYCLIC = [(0, 1, 2), (1, 2, 0), (2, 0, 1)]
RT = np.diag([1., 1., -1.])


def check_cubic_signs():
    # Independently polarize (1/2) |dA + [A,A]|^2 in an orthonormal
    # quaternion basis using [x,y] = 2 x cross y.
    rng = np.random.default_rng(93312)
    for _ in range(20):
        B = rng.normal(size=(3, 3))
        curl = rng.normal(size=(3, 3))
        value = 0.
        lam = .31
        U, chi = rng.normal(size=(2, 3))
        scalar = 0.
        for signs in product([-1., 1.], repeat=3):
            A = B.T*signs
            F = curl.T*signs
            for n, (a, b) in enumerate(PAIRS):
                F[n] += 2*np.cross(A[a], A[b])
            # These minus signs are from the logarithm at the saddle.
            value -= np.prod(signs)*np.sum(F*F)/16
            u = 2*np.dot(U, signs)
            z = np.dot(chi, signs)
            scalar -= np.prod(signs)*(4*lam*u**3-z*u**2)/8
        wedge_value = -2*sum(curl[i, n]*(B[j, a]*B[k, b]-B[j, b]*B[k, a])
                             for i, j, k in CYCLIC for n, (a, b) in enumerate(PAIRS))
        assert_allclose(value, wedge_value, atol=1e-12)
        assert_allclose(scalar, -192*lam*np.prod(U)
                        +8*sum(chi[i]*U[j]*U[k] for i, j, k in CYCLIC), atol=1e-12)
    print("PASS  Polarization of the two cubic actions")


def triangle(R, mass, n=52):
    # The entire integration cube lies outside the unit source balls.
    X, W = np.polynomial.legendre.leggauss(n)
    X, W = 6*X, 6*W
    H = 3*np.eye(3)-NORMALS.T @ NORMALS
    assert_allclose(np.linalg.eigvalsh(H), [1.5, 1.5, 3.])
    gaussian = (2*pi/mass)**1.5/np.sqrt(np.linalg.det(H))
    total = np.zeros(2)
    XY = np.stack(np.meshgrid(X, X, indexing="ij"), axis=-1)
    for z, weight in zip(X, W):
        V = np.concatenate((XY, np.full((n, n, 1), z)), axis=-1)
        Y = sqrt(R)*V[..., None, :]-R*NORMALS
        d = np.linalg.norm(Y, axis=-1)
        assert np.min(d) > 1
        prod = np.prod(R/d, axis=-1)*np.exp(-mass*(d.sum(axis=-1)-3*R))
        J = np.outer(W, W)*weight*prod
        total[0] += J.sum()
        if mass != 1.:
            continue
        l = 1/d[..., None]
        unit = Y*l
        # For U = const e^{-d}/d, Hess(U)/U equals
        # (1+3/d+3/d^2) unit unit^t - (1/d+1/d^2) I.
        B = (1+l+l*l)*POL-(1+3*l+3*l*l)*unit*np.sum(unit*POL, axis=-1, keepdims=True)
        curls = np.cross(-(1+l)*unit, POL)
        for i, j, k in CYCLIC:
            brackets = np.cross(B[..., j, :], B[..., k, :])
            total[1] -= 2*np.sum(J*np.sum(curls[..., i, :]*brackets, axis=-1))
    return total/gaussian


def check_geometry():
    for R in [128, 512, 2048, 8192]:
        scalar = triangle(R, .7)[0]
        integrals = triangle(R, 1.)
        print(f"Saddle R={R:4d}  scalar {scalar:.7f}  vector {integrals[1]:.7f}")
    assert_allclose(scalar, 1, atol=.001)
    assert_allclose(integrals, [1, 2*sqrt(3)], atol=.003)
    print("PASS  Interior mass-dependent scalar and Proca saddle coefficients")


def mons(d):
    return [(i, j, e) for i in range(d+1) for j in range(d+1)
            for e in range(2) if i+j+e <= d]


def multiply(d, component, m):
    # Reduced multiplication by p1, p2 or iE from degree d to degree d+1.
    out = {mon: k for k, mon in enumerate(mons(d+1))}
    src = mons(d)
    M = np.zeros((len(out), len(src)), dtype=complex)
    for k, (i, j, e) in enumerate(src):
        if component < 2:
            M[out[i+(component == 0), j+(component == 1), e], k] = 1
        elif e:
            M[out[i, j, 0], k] = 1j*m*m
            M[out[i+2, j, 0], k] = 1j
            M[out[i, j+2, 0], k] = 1j
        else:
            M[out[i, j, 1], k] = 1j
    return M


def evaluate_grid(d, m):
    x, w = np.polynomial.legendre.leggauss(12)
    p, q = np.meshgrid(1.2*x+1.5, 1.6*x-.1, indexing="ij")
    E = (p*p+q*q+m*m)**.5
    # The first component of the momentum stays above 0.3.
    samples = np.stack([p**a*q**b*E**e for a, b, e in mons(d)], axis=-1)
    return (samples*np.sqrt(np.outer(w, w)/(2*E))[..., None]).reshape(len(x)**2, -1)


def gram(d, m):
    # In a fixed degree cutoff, compute the smallest slot Rayleigh quotient
    # in the light-vector norm, factoring the graph of (P,Pw/m) for stability.
    N = np.vstack([multiply(d-1, i, m) for i in range(3)])
    W = np.hstack([multiply(d, i, m) for i in range(3)])
    embed = np.array([[int(u == v) for v in mons(d-1)] for u in mons(d+1)])
    assert_allclose(W @ N, -m*m*embed, atol=1e-13)
    M = evaluate_grid(d, m)
    Mp = evaluate_grid(d+1, m)
    if m:
        U = null_space(N.conj().T)
        basis = np.vstack((U, W @ U/m))
        Q = np.linalg.qr(basis, mode="reduced")[0]
    else:
        U = null_space(np.vstack((N.conj().T, W)))
        Q = np.vstack((U, np.zeros((W.shape[0], U.shape[1]))))
    a, b, c = np.split(Q[:3*M.shape[1]], 3)
    extra = Q[3*M.shape[1]:]
    norm = lambda X: X.conj().T @ X
    G = norm(M @ a)+norm(M @ b)-norm(M @ c)+norm(Mp @ extra)
    return float(min(np.linalg.eigvalsh(G)))


def check_proca():
    rng = np.random.default_rng(334217)
    for m in [.001, .05, 1., 10., 100.]:
        for p in rng.normal(size=(8, 2)):
            E = np.hypot(np.linalg.norm(p), m)
            w = np.r_[p, 1j*E]
            Pi = np.eye(3)+np.outer(w, w)/(m*m)
            B = Pi @ RT
            assert_allclose(B, B.conj().T)
            assert_allclose(np.linalg.eigvalsh(B), [0., 1., 1+2*p @ p/(m*m)], atol=2e-8)
            assert_allclose(w @ B, 0., atol=2e-8)
            P, Q = rng.normal(size=(2, 3))+1j*rng.normal(size=(2, 3))
            X, Y = (P @ w)/m, (Q @ (-w))/m
            assert_allclose(P @ B @ P.conj(), P @ RT @ P.conj()+abs(X)**2, atol=1e-8)
            assert_allclose(P @ Pi @ Q, P @ Q-X*Y, atol=1e-8)
    print("PASS  Reflection sign, Proca eigenvalues, null row and line contraction")
    for d in (1, 2, 3):
        minima = [gram(d, m) for m in [1., .1, .001, 1e-6, 1e-8, 0.]]
        assert min(minima) > 0.
        print("Mass-dependent slot minima, degree", d, [f"{x:.3g}" for x in minima])
    print("PASS  Light-vector quotient and massless transverse tests")


if __name__ == "__main__":
    check_cubic_signs()
    check_geometry()
    check_proca()
