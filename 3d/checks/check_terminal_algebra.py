"""Independent finite checks of the terminal-scale algebra.

Use Python 3 with NumPy and SymPy. No assertion is made here about limits.
"""
import math
import numpy as np
from numpy.testing import assert_allclose
import sympy as sp


def check_polar():
    rng = np.random.default_rng(76355)
    a = rng.standard_normal((128, 3)) * 0.1
    v = np.linalg.norm(a, axis=1)
    u = np.column_stack([np.cos(v), np.sinc(v / np.pi)[:, None] * a])
    identity = np.array([1., 0., 0., 0.])
    s, t = rng.uniform(0.1, 2, size=(2, 128))
    lhs = np.sum((u*t[:, None] - identity*s[:, None])**2, axis=1)
    rhs = (t-s)**2 + s*t*np.sum((u-identity)**2, axis=1)
    assert_allclose(lhs, rhs, atol=3e-15)
    print("PASS  radial gradient and SU(2) chord")


def check_rank():
    rng = np.random.default_rng(32227)
    n = 65
    length = 12
    c = 6.0
    jump = np.roll(np.eye(n), 1, axis=1)
    h = np.diag(2.2+rng.random(n)) - jump - jump.T
    t = np.eye(n) - h/c

    def compress(a, sites):
        keep = np.ones(n, bool)
        keep[sites] = False
        return a[np.ix_(keep, keep)]

    d1, d2 = [1, 2, 3], [31, 33]
    for power in range(1, length+1):
        def change(sites):
            return (np.trace(np.linalg.matrix_power(t, power))
                    - np.trace(np.linalg.matrix_power(compress(t, sites), power)))
        assert 0 <= change(d1+d2) <= len(d1+d2)
        assert_allclose(change(d1+d2), change(d1)+change(d2), atol=2e-13)

    deleted = d1+d2
    keep = np.ones(n, bool)
    keep[deleted] = False
    a, b = compress(h, deleted), compress(t, deleted)
    m = n - len(deleted)
    root, inv = np.zeros_like(a), np.zeros_like(a)
    bl = np.eye(m)
    for j in range(length+1):
        root += math.comb(2*j, j)*4.0**(-j)*bl/math.sqrt(c)
        inv += bl/c
        bl = b @ bl
    remainder = root @ a @ root - np.eye(m)
    logdet = np.linalg.slogdet(root)[1]
    traces = sum(np.trace(np.linalg.matrix_power(b, j))/j for j in range(1, 1201))
    assert_allclose(logdet, -0.5*m*np.log(c) + 0.5*traces
                    + 0.5*np.linalg.slogdet(np.eye(m)+remainder)[1], atol=5e-12)
    y, z, g = rng.normal(size=len(deleted)), rng.normal(size=m), 0.2
    f = h[np.ix_(keep, deleted)] @ y
    offset = -inv @ f

    def q(x):
        v = np.empty(n)
        v[keep], v[deleted] = x, y
        return 0.5*v @ h @ v

    lhs = -q(offset+g*root @ z)/g**2
    rhs = (-0.5*z @ z - 0.5*z @ remainder @ z
           - z @ root @ (np.eye(m)-a @ inv) @ f/g - q(offset)/g**2)
    assert_allclose(lhs, rhs, atol=5e-13)
    print("PASS  interlacing, local rank splitting, determinant and affine exponent")


def check_trees():
    x, t, h, u = sp.symbols("x t H u")
    a, b, c, d, e, f, w = sp.symbols("a b c d e f w")
    potential = (t*(a+b*x+c*x**2/2) + (d+e*x)*t**2/2 + f*t**3/6
                 + w*x**3/6)

    # Gaussian moments of the formal exponential. u counts inverse variance.
    # First index counts vertices, second counts source degree, third counts
    # the power of u. X is a centered real Gaussian of variance 1/(H*u).
    moms = {}
    for v in range(1, 5):
        terms = sp.Poly((-potential)**v / sp.factorial(v), t, x).terms()
        for (source, power), coeff in terms:
            if source > 3 or power % 2:
                continue
            key = v, source, v-power//2
            moms[key] = coeff * sp.factorial2(power-1)/h**(power//2)

    def convolution(p, q):
        r = {}
        for (i, j, k), a0 in p.items():
            for (ii, jj, kk), b0 in q.items():
                key = i+ii, j+jj, k+kk
                if i+ii <= 4 and j+jj <= 3:
                    r[key] = r.get(key, 0) + a0*b0
        return r

    # Extract u^1 in log E exp(-u potential).
    cur, connected = {(0, 0, 0): sp.S.One}, 0
    for v in range(1, 5):
        cur = convolution(cur, moms)
        connected += sp.Rational((-1)**(v+1), v) * sum(
            coeff*t**j for (i, j, k), coeff in cur.items() if k == 1)
    stationary = -b*t/h + (b*c/h**2-e/(2*h)-w*b**2/(2*h**3))*t**2
    energy = (h*x**2/2+potential).subs(x, stationary)
    assert sp.series(connected+energy, t, 0, 4).removeO().expand() == 0
    print("PASS  all cubic scalar tree multiplicities and signs in a toy potential")


if __name__ == "__main__":
    check_polar()
    check_rank()
    check_trees()
