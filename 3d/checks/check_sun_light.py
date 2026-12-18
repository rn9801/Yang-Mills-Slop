"""Finite checks for the residual curvature and low-energy calculations.

These compare the axial tree and plaquette projections on an open cube,
test deletion of a small number of rows, and check continuum normalizations
against independently inverted finite open-cube Laplacians. Only the
Gaussian model is used here. Python 3, NumPy and SciPy suffice.
"""
from itertools import combinations, product
from math import factorial, pi

import numpy as np
from numpy.testing import assert_allclose
from scipy.fft import dstn
from scipy.integrate import quad
from scipy.special import j0


def cells(n, k):
    for axes in combinations(range(3), k):
        for x in product(*(range(n - (i in axes)) for i in range(3))):
            yield axes, x


def differential(n, k):
    source = {a: i for i, a in enumerate(cells(n, k))}
    target = list(cells(n, k+1))
    d = np.zeros((len(target), len(source)))
    for i, (axes, x) in enumerate(target):
        for j, axis in enumerate(axes):
            face = axes[:j] + axes[j+1:]
            y = tuple(t + (l == axis) for l, t in enumerate(x))
            d[i, source[face, y]] = (-1)**j
            d[i, source[face, x]] = -(-1)**j
    return d


def axial_check(n=4):
    # Follow axes in order, so an edge in axis i lies on a tree path
    # exactly when all coordinates after i vanish.
    free = [any(x[k] for k in range(axis+1, 3))
            for (axis,), x in cells(n, 1)]
    d1 = differential(n, 1)[:, free]
    d2 = differential(n, 2)
    assert_allclose(d2 @ d1, 0.)
    projection = d1 @ np.linalg.solve(d1.T @ d1, d1.T)
    lap = d2 @ d2.T
    other = np.eye(len(d1)) - d2.T @ np.linalg.solve(lap, d2)
    assert_allclose(projection, other, atol=3e-14)
    p = 4*np.sin(np.pi*np.arange(1, n)/(2*n))**2
    eig = p[:, None, None]+p[None, :, None]+p[None, None, :]
    assert_allclose(np.linalg.eigvalsh(lap), np.sort(eig.ravel()), atol=3e-14)
    print(f"Open {n}^3 cube, {d1.shape[1]} tree-slice links, "
          f"{d1.shape[0]} plaquettes, curl and cube projections agree")

    # A deleted matrix can have zero modes. Choose the deleted rows
    # to be precisely the incident plaquettes of one non-tree link.
    retain = d1[:, 0] == 0
    X = d1[retain]
    rank = np.count_nonzero(~retain)
    assert_allclose(X[:, 0], 0.)
    a = np.eye(X.shape[1]) * 1.e-5
    cov0 = X @ np.linalg.solve(d1.T @ d1+a, X.T)
    cov = X @ np.linalg.solve(X.T @ X+a, X.T)
    assert np.linalg.eigvalsh(cov)[-1] < 1.
    vals = np.linalg.svd(cov-cov0, compute_uv=False)
    assert np.max(vals[rank:]) < 1.e-9
    assert np.sum(vals) <= rank+1.e-9
    print(f"After deleting {rank} plaquettes, trace norm of covariance "
          f"change on the retained rows is {np.sum(vals):.8f}")


def bump(r):
    v = (r/.9)**2
    return np.exp(-2*v/np.maximum(1-v, 1.e-15))


def limit():
    def integral(k):
        return 4*pi*quad(lambda r: r*r*bump(r)**k,
                         0., .9, epsabs=1.e-14, epsrel=1.e-13)[0]
    # Angular average of (p1^2+p2^2)/p^2, and the harmonic mean-value formula.
    return 2*integral(2)/3, integral(1)**2/(2*pi)


def open_cube(n, D, s):
    # The orthogonal projection onto curls in bare color coordinates
    # is I - d2^t (d2 d2^t)^(-1) d2. The cube Laplacian is Dirichlet.
    # Only f12 is nonzero, hence d2 f is a time difference. Use the sine
    # transform, with the sign (-1)^k on d2 f of a reflected profile.
    assert n % 2 == 1 and s % 2 == 0
    z = np.array([(n-1)//2]*3)
    z[2] -= s*D//2
    assert np.min(z) > D+1
    x = np.arange(-D, D+1)
    r = np.sqrt(x[:, None, None]**2+x[None, :, None]**2+x[None, None, :]**2)
    f = bump(r/D)*D**(-1.5)
    a = np.zeros((n-1,)*3)
    a[tuple(slice(c-D, c+D+1) for c in z)] = np.roll(f, -1, axis=2) - f
    a = dstn(a, type=1, norm="ortho", overwrite_x=True)
    p = 4*np.sin(np.pi*np.arange(1, n)/(2*n))**2
    np.square(a, out=a)
    weights = np.empty(n-1)
    for k in range(n-1):
        weights[k] = np.sum(a[:, :, k]/(p[:, None]+p[None, :]+p[k]))
    return np.sum(f*f)-weights.sum(), weights[::2].sum()-weights[1::2].sum()


def check_profile():
    a, b = limit()
    print(f"Continuum variance {a:.9f}, covariance at s=4 {b/4**3:.10f}")
    for n, D in [(125, 4), (189, 6)]:
        variance, covariance = open_cube(n, D, 4)
        print(f"Open cube H={n}, D={D}, variance {variance:.9f}, "
              f"covariance {covariance:.10f}")
    assert_allclose(variance, a, rtol=.01)
    assert_allclose(covariance, b/4**3, rtol=.06)
    for q in (3, 4, 8):
        m = q*(q-2)
        for s in (0., .5, 1., 2., 6.):
            # Sum moments of squared real Gaussian components by their
            # covariance. Normalize by the result at zero time shift.
            expected = 2*m*(b/(s+4)**3)**2 / (2*m*(b/4**3)**2)
            got = quad(lambda x: 4**6*x**5*np.exp(-(4+s)*x)/factorial(5),
                       0., np.inf, epsabs=1.e-14)[0]
            assert_allclose(got, expected, rtol=1.e-10)
    print("Normalized squared-curvature spectral moments agree with Gamma(6, rate 4)")
    # The radial Fourier transform of one constituent's spectral law.
    for u, s in product((0., .4, 2., 5., 8.), (0., 1., 4.)):
        t = 4+s
        char = quad(lambda x: 32*x*x*np.exp(-t*x)*j0(u*x), 0., np.inf,
                    epsabs=1.e-13, epsrel=1.e-12)[0]
        exact = (2*t*t-u*u)/(t*t+u*u)**2.5 * 4**3/2
        assert_allclose(char, exact, atol=1.e-12)
    print("Spatial characteristic functions agree with the Newton kernel derivatives")


if __name__ == "__main__":
    axial_check()
    check_profile()
