"""Phase signs, section equivariance and a spectral counterexample.

The last test shows why a finite inverse-square moment alone does not
imply a gap. The model measure used there is not a Yang--Mills spectrum.
"""
from math import atan, pi

import numpy as np
from numpy.testing import assert_allclose
from scipy.integrate import quad
from scipy.linalg import expm


def random_su(rng, n):
    x = rng.normal(size=(n, n)) + 1j*rng.normal(size=(n, n))
    u = np.linalg.qr(x)[0]
    u[:, -1] /= np.linalg.det(u)
    return u


def phase(q, a):
    return np.diag(np.exp(1j*a*np.array([-1.]+[1./(q-1)]*(q-1))))


def section(v):
    a, w = v[0], v[1:]
    u = w/np.linalg.norm(w)
    s = np.eye(len(v), dtype=complex)
    s[0, 0], s[0, 1:], s[1:, 0] = a, -w.conj(), w
    s[1:, 1:] += (a.conjugate()-1)*np.outer(u, u.conj())
    return s


def verify(rng, q):
    u, predictor = random_su(rng, q), random_su(rng, q)
    v = np.eye(q, dtype=complex)
    v[1:, 1:] = random_su(rng, q-1)
    a, b = rng.normal(size=2)
    h, k = rng.normal(size=(2, q)) + 1j*rng.normal(size=(2, q))
    gx, gy = phase(q, a), phase(q, b)
    beta = b-a
    shifted = gx @ u @ gx.conj().T
    corrected = shifted @ phase(q, -beta)
    expected = gx @ u @ gy.conj().T
    assert_allclose(corrected, expected, atol=2e-14)
    assert_allclose(np.linalg.norm(corrected-gx@predictor@gy.conj().T),
                    np.linalg.norm(u-predictor))
    sigma = section(u[:, 0])
    assert_allclose(sigma.conj().T @ sigma, np.eye(q), atol=2e-14)
    assert_allclose(np.linalg.det(sigma), 1., atol=2e-14)
    assert_allclose(section(shifted[:, 0]).conj().T @ shifted,
                    sigma.conj().T @ u, atol=2e-14)
    # Local section on the other branch.
    gen = np.diag(1j*np.array([-1.]+[1./(q-1)]*(q-1)))
    gen[1:, 0] = h[1:]
    gen[0, 1:] = -h[1:].conj()
    gen *= 0.02
    assert_allclose(gx @ (expm(gen) @ v) @ gx.conj().T,
                    expm(gx @ gen @ gx.conj().T) @ v, atol=2e-14)
    lhs = np.exp(-1j*beta)*expected @ (np.exp(1j*b)*gy @ k)
    rhs = np.exp(1j*a)*gx @ u @ k
    assert_allclose(lhs, rhs, atol=2e-14)
    z = np.vdot(h, u @ k)
    eps = 1e-6
    derivative = ((np.exp(-1j*eps*beta)*z).real
                  - (np.exp(1j*eps*beta)*z).real)/(2*eps)
    assert_allclose(derivative, beta*z.imag, atol=1e-8)


def spectral_example():
    # d rho = m^2 dm on (0,1), supported down to zero. The entire
    # inverse-square moment is 1. A positive transverse remainder at
    # nonzero momentum can still have a nonanalytic |p|^3 term.
    for p in (1., .2, .03, .001):
        f, _ = quad(lambda m: m*m/(p*p+m*m), 0, 1, epsabs=1e-12)
        assert_allclose(f, 1-p*atan(1/p), atol=1e-10)
        residual = p*p*(1-f)
        assert 0 < residual <= pi*p**3/2
        assert_allclose(residual/p**3, atan(1/p), atol=1e-8)


if __name__ == "__main__":
    rng = np.random.default_rng(1362)
    for n in (2, 3, 4, 7):
        for _ in range(10):
            verify(rng, n)
    spectral_example()
    print("PASS  Phase twist, residual sections, derivative sign and spectral example")
