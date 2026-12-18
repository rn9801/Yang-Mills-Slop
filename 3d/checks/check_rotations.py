"""Finite checks for the infinitesimal rotation argument.

Requires Python 3 and NumPy. The tests check signs, normalizations, and
a smooth classical profile. They do not verify the uniform RG bounds.
"""
import numpy as np
from numpy.testing import assert_allclose

rng = np.random.default_rng(184911)
axes = range(3)
omega = np.array([[0., -.41, .37], [.41, 0., -.55], [-.37, .55, 0.]])
shift = np.array([.23, .17, -.11])
unit = np.array([1., 0., 0., 0.])


def dot(x, y):
    return np.sum(x*y, axis=-1)


def mul(x, y):
    s, u = x[..., :1], x[..., 1:]
    t, v = y[..., :1], y[..., 1:]
    return np.concatenate((s*t-dot(u, v)[..., None], s*v+t*u+np.cross(u, v)), axis=-1)


def conj(x):
    return x*np.array([1., -1., -1., -1.])


def pure(x):
    return np.concatenate((np.zeros_like(x[..., :1]), x), axis=-1)


def expimag(x):
    a = np.linalg.norm(x, axis=-1, keepdims=True)
    return np.concatenate((np.cos(a), np.sinc(a/np.pi)*x), axis=-1)


def tr(x, i, s=1):
    return np.roll(x, -s, axis=i)


def v(x):
    return x@omega.T+shift


def points(n):
    mesh = 2./n
    return mesh, (np.moveaxis(np.indices((n,)*3), 0, -1)-n/2)*mesh


def face(links, i, j, sign=1):
    p = links[j] if sign == 1 else conj(tr(links[j], j, -1))
    return mul(mul(p, tr(links[i], j, sign)), conj(mul(links[i], tr(p, i))))


def field_variation(links, h):
    a, x = points(h.shape[0])
    w = v(x)/a
    dh = np.zeros_like(h)
    du = []
    div = 0.
    for i in axes:
        dh += .5*w[..., i:i+1]*(mul(links[i], tr(h, i))
            - tr(mul(conj(links[i]), h), i, -1))
        wi = w+.5*omega[:, i]
        u = np.zeros_like(h[..., 1:])
        for j in axes:
            if i != j:
                p = face(links, i, j, 1)-face(links, i, j, -1)
                div -= 1.5*np.sum(wi[..., j]*p[..., 0])
                u += .5*wi[..., j:j+1]*p[..., 1:]
        du.append(u)
    return dh, np.asarray(du), div


def random_checks(n=5):
    size = (n,)*3
    links = expimag(rng.normal(size=(3,)+size+(3,)))
    h = rng.normal(size=size+(4,))
    dh, du, div = field_variation(links, h)
    assert_allclose(np.sum(dot(h, dh)), 0., atol=1e-12)
    assert_allclose(div, 0., atol=1e-12)
    gauge = expimag(rng.normal(size=size+(3,)))
    rotated = np.asarray([mul(mul(gauge, links[i]), conj(tr(gauge, i))) for i in axes])
    dh_new, du_new, div_new = field_variation(rotated, mul(gauge, h))
    assert_allclose(dh_new, mul(gauge, dh), atol=1e-12)
    assert_allclose(du_new, mul(mul(gauge, pure(du)), conj(gauge))[..., 1:], atol=1e-12)
    assert_allclose(div_new, 0., atol=1e-12)
    # Haar divergence in the three left-invariant coordinate directions.
    p = face(links, 0, 1)
    eps = 1.e-5
    direct = np.zeros(size)
    for i in axes:
        e = np.eye(3)[i]
        direct += (mul(p, expimag(-eps*e))[..., 1+i]
                   - mul(p, expimag(eps*e))[..., 1+i])/(2*eps)
    assert_allclose(direct, -3*p[..., 0], atol=1.e-10)
    # Reversal maps a based plaquette to the conjugate inverse.
    i, j = 0, 1
    rev = mul(mul(tr(links[j], i), conj(tr(links[i], j))), mul(conj(links[j]), links[i]))
    assert_allclose(rev, mul(conj(links[i]), mul(conj(p), links[i])), atol=1.e-13)
    print("PASS  Quaternion variation, gauge covariance, mass cancellation and Haar divergence")


def profile(x):
    """Analytic near its nonzero set, with seven continuous derivatives."""
    b = np.array([.06, -.11, .02])
    y = x-b
    r = 1.-dot(y, y)/.77**2
    f = np.maximum(r, 0.)**8
    df = -16./.77**2*dot(v(x), y)*np.maximum(r, 0.)**7
    return f, df


def linear_checks():
    """Compact stencils avoid a seam in the affine coefficient."""
    n = 17
    a, x = points(n)
    w = v(x)/a

    def sample():
        out = np.zeros((n,)*3)
        out[6:-6, 6:-6, 6:-6] = rng.normal(size=(n-12,)*3)
        return out

    def d(f):
        return np.asarray([tr(f, i)-f for i in axes])

    def delta(f):
        return sum(2*f-tr(f, i)-tr(f, i, -1) for i in axes)

    def maxwell(A):
        div = sum(tr(A[i], i, -1)-A[i] for i in axes)
        return np.asarray([delta(q) for q in A])-d(div)

    def J0(f, u):
        return sum(.5*u[..., i]*(tr(f, i)-tr(f, i, -1)) for i in axes)

    def J1(A):
        M = [.5*(A[j]+tr(A[j], j, -1)) for j in axes]
        return np.asarray([J0(A[i], w+.5*omega[:, i])
                           + sum(.5*omega[j, i]*(M[j]+tr(M[j], i))
                                 for j in axes) for i in axes])

    f = sample()
    A = np.stack([sample() for _ in axes])
    assert_allclose(delta(J0(f, w)), J0(delta(f), w), atol=3.e-13)
    assert_allclose(J1(d(f)), d(J0(f, w)), atol=3.e-13)
    assert_allclose(maxwell(J1(A)), J1(maxwell(A)), atol=3.e-13)
    assert_allclose(np.sum(A*J1(A)), 0., atol=3.e-13)
    print("PASS  Skew rotation generator and exact free operator commutators")


def custodial_checks(n=9):
    """Test the sign and metric in the Ward identity on a finite torus."""
    a, gstar = 1./n, .81
    size = (n,)*3
    links = expimag(rng.normal(size=(3,)+size+(3,)))
    h = a*gstar*rng.normal(size=size+(4,))
    alpha = rng.normal(size=size+(3,))
    active = (slice(2, 5),)*3
    alpha[(slice(1, 6),)*3] = [.4, 1., -.7]
    xi = np.zeros((3,)+size+(3,))
    xi[(slice(None),)+active] = rng.normal(size=(3, 3, 3, 3, 3))

    def log_terms(q):
        field = mul(h, expimag(-q*alpha))
        result = np.zeros(2)
        for i in axes:
            u = mul(links[i], tr(field, i))
            result[0] -= .5*np.sum(dot(u-field, u-field))
            result[1] += np.sum(dot(a*xi[i], mul(conj(field), u)[..., 1:]))
        return result/(a*gstar*gstar)

    predicted = np.zeros(2)
    for i in axes:
        current = mul(conj(h), mul(links[i], tr(h, i)))[..., 1:]/(a**3*gstar*gstar)
        predicted[0] += a**3*np.sum(dot(current, (tr(alpha, i)-alpha)/a))
        predicted[1] -= a**3*np.sum(dot(current, 2.*np.cross(alpha, xi[i])))
    hs = 5.e-5
    derivative = (log_terms(-2*hs)-8*log_terms(-hs)
                  +8*log_terms(hs)-log_terms(2*hs))/(12*hs)
    assert_allclose(derivative, predicted, atol=1.e-8, rtol=5.e-9)
    print("PASS  Kinetic and tested custodial variations with physical current units")


def source(x):
    f, df = profile(x)
    m = np.array([[.6, .3, -.1], [-.5, .7, .2], [.1, .4, .4]])
    c = np.array([.8, -.2, .3])
    xi = f[..., None, None]*(1.+dot(x, c))[..., None, None]*m
    dxi = (df*(1.+dot(x, c))+f*dot(v(x), c))[..., None, None]*m-omega@xi
    return xi, dxi


def run_profile(n, check_fd=False):
    a, x = points(n)
    f, df = profile(x)
    g, _ = profile(x[..., [1, 2, 0]])
    h = a*(np.stack((g, f, f*g, f+.6*g), axis=-1)+f[..., None]*pure(x))
    links, xi, dxi = [], [], []
    for i in axes:
        y = x+.5*a*np.eye(3)[i]
        p, _ = profile(y)
        q, _ = profile(y[..., [1, 2, 0]])
        r = np.roll(np.stack((p, p*q, .37*q), axis=-1), i, axis=-1)
        links.append(expimag(a*r))
        test, dtest = source(y)
        xi.append(a*test[..., i, :])
        dxi.append(a*dtest[..., i, :])
    links, xi, dxi = map(np.asarray, (links, xi, dxi))
    z, dz = a*a*f, a*a*df
    dh, du, div = field_variation(links, h)
    assert abs(div) < 1.e-8
    dlinks = mul(pure(du), links)
    rho, lam = .09*a*a, .71
    h2, dh2 = dot(h, h), 2*dot(h, dh)
    pieces = np.zeros(5)
    pieces[2] = np.sum(2*lam*(h2-rho)*dh2)
    pieces[3] = -np.sum(dz*h2+z*dh2)
    for i in axes:
        t = mul(links[i], tr(h, i))
        dt = mul(dlinks[i], tr(h, i))+mul(links[i], tr(dh, i))
        pieces[1] += np.sum(dot(t-h, dt-dh))
        jh = mul(conj(h), t)[..., 1:]
        djh = (mul(conj(dh), t)+mul(conj(h), dt))[..., 1:]
        pieces[4] -= np.sum(dot(dxi[i], jh)+dot(xi[i], djh))
        for j in range(i):
            first = mul(links[i], tr(links[j], i))
            second = mul(links[j], tr(links[i], j))
            dfirst = mul(dlinks[i], tr(links[j], i))+mul(links[i], tr(dlinks[j], i))
            dsecond = mul(dlinks[j], tr(links[i], j))+mul(links[j], tr(dlinks[i], j))
            pieces[0] += np.sum(dot(first-second, dfirst-dsecond))
    if check_fd:
        def act(s):
            hs = h+s*dh
            hh = dot(hs, hs)
            us = mul(expimag(s*du), links)
            res = np.array([0., 0., np.sum(lam*(hh-rho)**2), -np.sum((z+s*dz)*hh), 0.])
            for i in axes:
                t = mul(us[i], tr(hs, i))
                res[1] += .5*np.sum(dot(t-hs, t-hs))
                res[4] -= np.sum(dot(xi[i]+s*dxi[i], mul(conj(hs), t)[..., 1:]))
                for j in range(i):
                    p = face(us, i, j)-unit
                    res[0] += .5*np.sum(dot(p, p))
            return res
        eps = 2.e-5
        assert_allclose((act(eps)-act(-eps))/(2*eps), pieces, rtol=2e-6, atol=1e-10)
        print("PASS  Direct finite differences for gauge, scalar, potential and both source variations")
    return pieces/a


if __name__ == "__main__":
    random_checks()
    linear_checks()
    custodial_checks()
    values = np.stack([run_profile(n, n == 12) for n in (12, 24, 48)])
    norms = np.linalg.norm(values, axis=1)
    print("Scaled classical variation norms on 12³, 24³, 48³ grids", norms)
    assert norms[-1] < .35*norms[-2] < .16*norms[0]
    print("PASS  Decay on smooth profiles with an affine Killing field")
