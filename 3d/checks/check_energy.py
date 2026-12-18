"""Finite checks for the SU(2) block variables and local completion.

Dependencies: Python 3 and NumPy.  Run with python3 check_energy.py.
These are finite algebraic and numerical tests, independent of the estimates
uniform in volume, number of blocking steps and physical mesh.
"""

from itertools import permutations, product

import numpy as np
from numpy.testing import assert_allclose


L = 3
J = 6
RADIUS = (J + 3) * L
SIDE = 2 * RADIUS + 1
ETA = L**-3
ONE = np.array((1.0, 0, 0, 0))
SIGNS = np.array((1.0, -1, -1, -1))
ORDERS = tuple(permutations(range(3)))


def quat(p, q):
    """Hamilton product with leading batch dimensions."""
    a, b, c, d = np.moveaxis(p, -1, 0)
    x, y, z, w = np.moveaxis(q, -1, 0)
    return np.stack(
        (a*x-b*y-c*z-d*w, a*y+b*x+c*w-d*z, a*z-b*w+c*x+d*y, a*w+b*z-c*y+d*x),
        axis=-1,
    )


def conj(p):
    return p * SIGNS


def norm(p):
    return np.sqrt((p*p).sum(axis=-1, keepdims=True))


def unit(p):
    return p / norm(p)


def exp_q(v):
    t = norm(v)
    return np.concatenate((np.cos(t), np.sinc(t / np.pi)*v), axis=-1)


def clip(p):
    return p / np.maximum(1.0, norm(p) / ETA)


def prefixes(links):
    """One ordered prefix at each position of every coordinate line."""
    pref = []
    for axis, field in enumerate(links):
        current = np.moveaxis(field, axis, 0)
        result = np.empty_like(current)
        result[0] = ONE
        for j in range(1, len(result)):
            result[j] = quat(result[j-1], current[j-1])
        pref.append(np.moveaxis(result, 0, axis))
    return pref


def sweep(f, pref, axis):
    """Average a row through all starts in one coordinate direction.

    The path product from u to x along an axis is B(u)^(-1) B(x),
    where B is the prefix on the whole line.
    """
    return quat(quat(f, conj(pref)).mean(axis=axis, keepdims=True), pref)


def path_average(f, pref):
    """Apply the order-averaged two-endpoint matrix, dividing by the volume."""
    total = np.zeros_like(f)
    for order in ORDERS:
        a = f
        for i in order:
            a = sweep(a, pref[i], i)
        total += a
    return total / len(ORDERS)


def frame(pref):
    shape = pref[0].shape
    root = tuple(i // 2 for i in shape[:3])
    delta = np.zeros(shape)
    delta[root] = np.prod(shape[:3]) * ONE
    k = path_average(delta, pref)
    b = path_average(k, pref)
    if np.any(norm(b) < 0.5):
        raise AssertionError("Test field left the analytic frame branch")
    omega = unit(b)
    assert_allclose(omega[root], ONE, atol=2e-13)
    return omega


def check_path_sums(rng):
    shape = (3, 3, 3)
    grid = tuple(product(*map(range, shape)))
    links = [unit(rng.normal(size=shape+(4,))) for _ in range(3)]
    pref = prefixes(links)
    f = rng.normal(size=shape+(4,))
    exact = np.zeros_like(f)
    for x, z, order in product(grid, grid, ORDERS):
        p = list(z)
        value = f[z]
        for i in order:
            while p[i] != x[i]:
                if p[i] < x[i]:
                    value = quat(value, links[i][tuple(p)])
                    p[i] += 1
                else:
                    p[i] -= 1
                    value = quat(value, conj(links[i][tuple(p)]))
        exact[x] += value
    assert_allclose(path_average(f, pref), exact/(len(grid)*len(ORDERS)), atol=3e-14)
    print("PASS  Fast path averages equal direct ordered path sums")


def weights():
    w = np.array([1.0])
    for _ in range(J):
        w = np.convolve(w, np.ones(L) / L)
    w = np.pad(w, (SIDE-len(w))//2)
    return w[:, None, None, None]*w[None, :, None, None]*w[None, None, :, None]


def predictor(links, h):
    pref = prefixes(links)
    left = (slice(0, SIDE), slice(None), slice(None))
    right = (slice(L, L+SIDE), slice(None), slice(None))
    a = frame([p[left] for p in pref])
    b = frame([p[right] for p in pref])
    line = quat(conj(pref[0][left]), pref[0][right])
    w = weights()
    x = quat(quat(a, line), conj(b))
    raw = np.sum(w*x, axis=(0, 1, 2))
    if norm(raw) < 0.5:
        raise AssertionError("Test field left the analytic link branch")
    q = unit(raw)
    p = L*np.sum(w*quat(a, clip(h[left])), axis=(0, 1, 2))
    r = L*np.sum(w*quat(b, clip(h[right])), axis=(0, 1, 2))
    return q, p, r


def vector_profile(coords, i):
    x, y, z = np.moveaxis(coords, -1, 0)
    t = i + 1
    return np.stack((np.sin(0.7*t + x + y), np.cos(t + z - 2*x),
                     0.5*np.cos(0.3*t + x - y + z)), axis=-1)


def scalar_profile(coords):
    x, y, z = np.moveaxis(coords, -1, 0)
    return np.stack((np.cos(x-y), np.sin(1+z), np.cos(2+y), np.sin(3+2*z+x)), axis=-1)


def smooth_data(theta):
    coords = np.moveaxis(np.indices((SIDE+L, SIDE, SIDE), dtype=float), 0, -1)-RADIUS
    links = [exp_q(theta*vector_profile(theta*(coords + 0.5*np.eye(3)[i]), i))
             for i in range(3)]
    h = theta*scalar_profile(theta*coords)
    return links, h


def check_predictor(rng):
    errors = []
    for theta in (0.01, 0.005, 0.0025):
        links, h = smooth_data(theta)
        assert norm(h).max() < ETA
        q, p, r = predictor(links, h)
        target = L*theta*np.eye(3)[0]
        q0 = exp_q(L*theta*vector_profile(target/2, 0))
        p0 = L*theta*scalar_profile(np.zeros(3))
        r0 = L*theta*scalar_profile(target)
        errors.append([np.linalg.norm(a-b) for a,b in ((q,q0),(p,p0),(r,r0))])
    errors = np.array(errors)
    rates = np.log2(errors[:-1]/errors[1:])
    if not np.all((rates > 2.8) & (rates < 3.2)):
        raise AssertionError(f"Expected cubic errors, measured orders {rates}")
    print("PASS  Smooth-profile errors for gauge and both scalar predictions")
    print("      empirical orders", np.around(rates, 4).tolist())

    # The same analytic frame branch remains valid under a rough gauge.
    h = rng.normal(size=h.shape)
    q, p, r = predictor(links, h)
    assert norm(p) <= L*ETA and norm(r) <= L*ETA
    twist = unit(rng.normal(size=h.shape))
    custodial = unit(rng.normal(size=4))
    rotated = [quat(quat(twist, link), conj(np.roll(twist, -1, axis=i)))
               for i, link in enumerate(links)]
    qg, pg, rg = predictor(rotated, quat(quat(twist, h), conj(custodial)))
    left = twist[RADIUS, RADIUS, RADIUS]
    right = twist[RADIUS+L, RADIUS, RADIUS]
    assert_allclose(qg, quat(quat(left, q), conj(right)), atol=5e-13)
    assert_allclose(pg, quat(quat(left, p), conj(custodial)), atol=5e-13)
    assert_allclose(rg, quat(quat(right, r), conj(custodial)), atol=5e-13)
    print("PASS  Gauge and custodial covariance with radial clipping")

    # Spatial inversion about the central bond midpoint exchanges the roots.
    rev = (slice(None, None, -1),)*3
    flipped = [conj(np.roll(link[rev], -1, axis=i)) for i,link in enumerate(links)]
    qr, pr, rr = predictor(flipped, h[rev])
    assert_allclose(qr, conj(q), atol=5e-13)
    assert_allclose(pr, r, atol=5e-13)
    assert_allclose(rr, p, atol=5e-13)
    print("PASS  Reversing all axes inverts the bond and exchanges its scalar frames")



def check_completion(rng):
    # The transported matrices need not satisfy a flat isometry.
    for _ in range(50):
        m, p, n, k = 15, 13, 9, 7
        M = rng.normal(size=(p+n, m))
        N = rng.normal(size=(k, m))
        e, y, ep, vp = (rng.normal(size=i) for i in (p,n,m,m))
        v, z = np.split(M @ vp, [p])
        fine, coarse, noise = rng.random(3)
        summands = [
            fine - v@e + 0.5*(v@v),
            noise - z@y + 0.5*(z@z),
            vp@ep - 0.5*(vp@vp) - coarse/L,
            vp@(M.T@np.r_[e, y]-ep),
            0.5*np.linalg.norm(N@vp)**2,
            0.5*vp@(np.eye(m)-M.T@M-N.T@N)@vp,
        ]
        assert_allclose(sum(summands), fine + noise - coarse/L, atol=6e-13)
    print("PASS  Energy identity with nonzero transport defect")

    r = 0.3
    lam = 1.2
    h = rng.normal(size=(L**3, 4))
    H = rng.normal(size=4)
    w = np.sqrt(2*lam)*((h*h).sum(axis=1)-r*r)
    wc = np.sqrt(2*lam)*(H@H - (L*r)**2)
    cost = 0.5*w@w - 0.5*wc**2/L
    deviation = w - wc/L**2
    mismatch = (wc/L)*(L**2*w.mean()-wc)
    assert_allclose(cost, 0.5*deviation@deviation + mismatch, atol=2e-12)
    repeated = np.sqrt(2*lam)*((H/L)@(H/L)-r*r)
    assert_allclose(repeated, wc/L**2, atol=1e-14)
    print("PASS  Site-potential isometry and exact constant-background matching")


def main():
    rng = np.random.default_rng(9130705)
    check_path_sums(rng)
    check_completion(rng)
    check_predictor(rng)


if __name__ == "__main__":
    main()
