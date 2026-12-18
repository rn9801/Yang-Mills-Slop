"""Finite sign, filter, energy and Gaussian checks for sharp_hessian.tex and pins.tex.

Run python3 check_sharp.py beside check_energy.py, with NumPy. These tests
do not establish any of the uniform bounds in the manuscript.
"""

from itertools import combinations, product
from functools import lru_cache

import numpy as np
from numpy.testing import assert_allclose

from check_energy import ONE, conj, exp_q, quat


PAIRS = tuple(combinations(range(3), 2))
I = np.eye(3)


def wedge(k):
    a, b, c = k
    return np.array([[-b, a, 0], [-c, 0, a], [0, -c, b]])


def filters(p, depth, kappa, L=3, J=6):
    """Bare and propagated filters, analytic products in sine notation."""
    G = np.zeros(4, dtype=p.dtype)
    for j in range(depth+1):
        P = L**j
        k = (p + 2*np.pi*np.arange(-(P//2), P//2+1)[:, None])/P
        a = (np.sinc(P*k/(2*np.pi))/np.sinc(k/(2*np.pi)))**2
        if np.isrealobj(p):
            assert_allclose(np.sum(a, axis=0), 1, atol=3e-13)
            assert_allclose(np.sum(a*a, axis=0),
                            1-2*(1-P**-2)*np.sin(p/2)**2/3, atol=3e-13)
        f = np.meshgrid(*a.T, indexing="ij")
        weight = (f[0]*f[1]*f[2])**J/P**2
        if j < depth:
            weight = weight/kappa
        else:
            wave = np.meshgrid(*((2*np.sin(k/2))**2).T, indexing="ij")
            weight = weight/sum(wave)
        G[:3] += [np.sum(weight*t) for t in f]
        G[3] += weight.sum()
    return G


def metrics(p, depth=1, kappa=3., sigma=5.):
    """Build both metrics by inversion of the flat inverse metric."""
    k = 2*np.sin(p/2)
    D = wedge(k)
    delta = np.array([[k[2], -k[1], k[0]]])
    if np.linalg.norm(p):
        G = filters(p, depth, kappa)
        rho = (k*k/G[:3]).sum()
        H_A = np.diag([1/(rho*G[i]*G[j]) for i, j in PAIRS])
        H_s = np.diag(1/(rho*G[3]*G[:3]))
    else:
        H_A, H_s = I, I
    sig = sigma if depth else 0.

    def modify(H, d):
        R = np.linalg.inv(H)
        return np.linalg.inv(R + sig*R @ d.T @ d @ R)

    return H_A, H_s, modify(H_A, delta), modify(H_s, D)


def symbol(p, r, lam, depth=1, kappa=3., site=False):
    k = 2*np.sin(p/2)
    D = wedge(k)
    H_A, H_s, _, M_s = metrics(p, depth, kappa)
    K_s = k @ H_s @ k + 8*lam*r*r
    K_A = D.T @ H_A @ D + r*r*M_s
    if site:
        B = np.diag(np.exp(.5j*p))
        K_A = B @ K_A @ np.linalg.inv(B)
    return K_s, K_A


def check_filters(rng):
    r = 1e-4
    points = [np.zeros(3), np.ones(3)*np.pi, np.array([np.pi, .2, 0]),
              np.array([-np.pi, 0, np.pi]), np.array([r, r/3, -r/2])]
    points.extend(rng.uniform(-np.pi, np.pi, size=(8, 3)))
    count = 0
    for p, depth, kappa in product(points, range(4), [.1, 3., 25.]):
        H_A, H_s, M_A, M_s = metrics(p, depth, kappa)
        k = 2*np.sin(p/2)
        D = wedge(k)
        assert_allclose(M_A @ D, H_A @ D, rtol=1e-7, atol=2e-10)
        assert_allclose(M_s @ k, H_s @ k, rtol=1e-7, atol=2e-10)
        if np.linalg.norm(p):
            G = filters(p, depth, kappa)
            assert np.all(G[:3]/G[3] >= np.cos(p/2)**2-1e-12)
            assert_allclose(k @ H_s @ k, 1/G[3], rtol=1e-10)
        w = rng.normal(size=3)
        w /= np.linalg.norm(w)
        dot = wedge(np.cos(p/2)*w)
        assert min(np.linalg.eigvalsh(H_s-dot.T @ H_A @ dot)) >= -1e-10
        for lam in (.01, .125, 1.):
            gam = r*(1-r**.5)*min(1, (8*lam)**.5)
            Ks, KA = symbol(p+1j*gam*w, r, lam, depth, kappa)
            assert Ks.real > 0 and min(np.linalg.eigvalsh((KA + KA.T.conj())/2)) > 0
            count += 1
    print("PASS  Pointwise filter, metric and midpoint displacement checks", count)

    # Deliberately incorrect placement at initial vertices. The shifted
    # Hermitian form has the wrong sign along a real longitudinal wave.
    p = np.array([1.5, 1.5, 0.])
    w = np.array([1., -1., 0.])/2**.5
    a = np.array([1., 1., 0.])/2**.5
    z = p+1j*r*(1-r**.5)*w
    vals = [float((a @ symbol(z, r, 1., 1, 1e4, site)[1] @ a).real/r**2)
            for site in [False, True]]
    assert vals[0] > 0 and vals[1] < 0
    print("PASS  Longitudinal form divided by r^2, midpoint and incorrect site", vals)


def check_nonlinear_energy(rng):
    """Evaluate nonlinear SU(2) rows for all eight independent axis reversals."""
    side = 3
    size = (side,)*3
    r, lam = .73, .39
    u = rng.normal(size=size)
    A = rng.normal(size=size+(3, 3))
    Uf = np.fft.fftn(u, norm="ortho")
    Af = np.fft.fftn(A, axes=(0, 1, 2), norm="ortho")
    pgrid = 2*np.pi*np.fft.fftfreq(side)
    exact = 0.
    for x in np.ndindex(size):
        p = pgrid[list(x)]
        a = Af[x]*np.exp(-.5j*p)[:, None]
        Ks, KA = symbol(p, r, lam)
        exact += Ks*abs(Uf[x])**2 + np.vdot(a, KA @ a).real

    cd = 1e-4
    for orient in product([1, -1], repeat=3):
        LA = np.zeros(size+(3, 3), complex)
        Ls = np.zeros_like(LA)
        for x in np.ndindex(size):
            p = pgrid[list(x)]*orient
            _, _, Ma, Ms = metrics(p)
            for M, l, t in [(Ma, LA, [p[i]+p[j] for i, j in PAIRS]), (Ms, Ls, p)]:
                e, V = np.linalg.eigh(M-cd*I)
                assert min(e) > 0.
                B = np.diag(np.exp(.5j*np.array(t)))
                l[x] = B @ V @ np.diag(np.sqrt(e)) @ V.T @ B.T.conj()
        LA, Ls = [np.fft.ifftn(X, axes=(0, 1, 2)) for X in [LA, Ls]]
        assert max(abs(LA.imag).max(), abs(Ls.imag).max()) < 1e-10

        def energy(t):
            U = [exp_q(t*A[..., i, :]) for i in range(3)]
            links = [v if orient[i] == 1 else conj(np.roll(v, 1, axis=i))
                     for i, v in enumerate(U)]
            h = (r+t*u)[..., None]*ONE
            Dh = np.stack([quat(v, np.roll(h, -orient[i], axis=i))-h
                           for i, v in enumerate(links)], axis=-2)
            face = []
            for i, j in PAIRS:
                part = lambda i, j: quat(links[i], np.roll(links[j], -orient[i], axis=i))
                face.append(quat(part(i, j), conj(part(j, i))))
            F = np.stack(face, axis=-2)
            value = cd*(np.sum((F-ONE)**2)+np.sum(Dh**2))/2
            value += lam*np.sum(((r+t*u)**2-r*r)**2)
            F[..., 0] = 0
            rows = np.zeros_like(F)
            grads = np.zeros_like(Dh)
            for d in product([-1, 0, 1], repeat=3):
                P = np.broadcast_to(ONE, size+(4,))
                v = [0, 0, 0]
                for i, n in enumerate(d):
                    if not n:
                        continue
                    if n < 0:
                        v[i] = -1
                    edge = np.roll(U[i], tuple(-a for a in v), axis=(0, 1, 2))
                    P = quat(P, edge if n == 1 else conj(edge))
                    v[i] = n
                P = P[..., None, :]
                key = tuple(-v for v in d)
                Y = quat(quat(P, np.roll(F, key, axis=(0, 1, 2))), conj(P))
                X = quat(P, np.roll(Dh, key, axis=(0, 1, 2)))
                rows += LA[key].real @ Y
                grads += Ls[key].real @ X
            return value + (np.sum(rows**2)+np.sum(grads**2))/2

        eps = 1.e-5
        actual = (energy(eps)+energy(-eps))/eps**2
        assert_allclose(actual, exact, rtol=1.e-8)
    print("PASS  Nonlinear transported SU(2) finite-torus Hessians for 8 orientations")


def check_pins(rng):
    C = np.array([[1., .2, -.25], [.2, .9, .3], [-.25, .3, 1.1]])
    z = rng.normal(size=3)

    def integrand(vals, edges):
        U = np.diag(np.diag(C))
        for (i, j), val in zip(PAIRS, vals):
            U[i, j] = U[j, i] = C[i, j]*val
        R = np.linalg.inv(U)
        h = R @ z
        p = np.exp(-z @ h/2)/(np.linalg.det(U)*(2*np.pi)**3)**.5

        @lru_cache(None)
        def hermite(labels):
            if not labels:
                return 1
            i, rest = labels[0], labels[1:]
            return h[i]*hermite(rest)-sum(R[i, k]*hermite(rest[:j]+rest[j+1:])
                                           for j, k in enumerate(rest))

        return p*hermite(sum((PAIRS[e] for e in edges), ()))*np.prod([C[PAIRS[e]] for e in edges])

    t, weights = np.polynomial.legendre.leggauss(12)
    nodes = list(zip((t+1)/2, weights/2))
    total = integrand(np.zeros(3), ())
    for i in range(3):
        for a, u in nodes:
            total += u*integrand(I[i]*a, (i,))
            for j in range(3):
                if j == i:
                    continue
                for b, v in nodes:
                    # Split the square into the two time orderings.
                    total += a*u*v*integrand(a*(I[i]*(1-b)+b), (i, j))
    assert_allclose(total, integrand(np.ones(3), ()), rtol=1e-11)

    for _ in range(50):
        trial = rng.normal(size=(20, 20))
        H = trial.T @ trial + np.eye(20)
        C = np.linalg.inv(H)
        pins = rng.normal(size=7)
        omit = rng.normal(size=(7, 7))
        omit += omit.T
        opt = -np.linalg.solve(H[7:, 7:], H[7:, :7] @ pins)
        field = np.r_[pins, opt]
        beta = pins @ omit @ pins/2
        left = beta - pins @ np.linalg.solve(C[:7, :7], pins)/2
        active = H.copy()
        active[:7, :7] -= omit
        assert_allclose(left, -field @ active @ field/2, rtol=1e-12, atol=1e-10)
    print("PASS  Three-group forest interpolation with repeated ends and 50 pin minima")


if __name__ == "__main__":
    rng = np.random.default_rng(20261218)
    check_filters(rng)
    check_nonlinear_energy(rng)
    check_pins(rng)
