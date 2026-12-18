"""Diagnostic identities for pressure rotations and Fourier inversion."""
import numpy as np
from scipy.integrate import quad
from scipy.special import j0


def check_rotations():
    rng = np.random.default_rng(2026)
    for _ in range(200):
        t = rng.uniform(.5, 2)
        v, w = rng.uniform(40 * t, 130 * t, 2)
        u, d = rng.uniform(-.5, .5, 2) * [v, w]
        r, z = np.hypot(t, u), np.linalg.norm([t, u, d])
        p, q = t * v / r, r * w / z
        first = np.array([[t, -0., 0], [u, v, 0], [d, 0, w]])
        O1 = np.array([[-u/r, t/r, 0], [t/r, u/r, 0], [0, 0, 1]])
        second = O1 @ first[:, [1, 0, 2]]
        np.testing.assert_allclose(second, [[p, 0, 0], [v*u/r, r, 0], [0,d,w]], atol=1e-12)
        second[1,0] = 0
        O2 = np.array([[0, -d/z, r/z], [0, r/z, d/z], [1, 0, 0]])
        third = O2 @ second[:, [2, 1, 0]]
        np.testing.assert_allclose(third, [[q,0,0], [w*d/z,z,0], [0,0,p]], atol=1e-12)
        assert abs(p*q*z/(t*v*w)-1) < 1e-14
        if z <= 2*t:
            assert min(p,q) >= 4*t
    print("PASS  two rotations with shift removal and volume cancellation")


def check_transform():
    for t, m, p in [(1.,1.,.37), (4.,.75,1.4), (2.,1.7,4.0)]:
        integral = 2*np.pi*t*quad(
            lambda s: np.exp(-m*s)*j0(p*np.sqrt(s*s-t*t)), t, np.inf,
            epsabs=1e-14, epsrel=1e-13, limit=500
        )[0]
        omega = np.hypot(m, p)
        exact = 2*np.pi*t*np.exp(-t*omega)/omega
        assert abs(integral / exact - 1) < 1e-9
    print("PASS  Fourier transform against three direct Bessel quadratures")


def check_sector_sampling():
    t, v, w = 4, 60., 48.
    n1, n2 = 300, 240
    k = np.fft.fftfreq(n1, 1/n1)
    l = np.fft.fftfreq(n2, 1/n2)
    z = np.sqrt(t*t + (k*v/n1)[:,None]**2 + (l*w/n2)[None,:]**2)
    E = [1.0, 1.1, 1.1, 1.35, 1.4, 2.7]
    values = v*w*t*sum(np.exp(-e*z) for e in E)/(z*16*t*t)
    modes = np.fft.fft2(values).real/(n1*n2)
    p2 = (2*np.pi*k[:,None]/v)**2+(2*np.pi*l[None,:]/w)**2
    exact = 2*np.pi/(16*t)*sum(np.exp(-t*np.sqrt(e*e+p2))/np.sqrt(e*e+p2) for e in E)
    delta = np.max(np.abs(modes-exact))
    assert delta < 1e-10, delta
    print("PASS  two-dimensional sampled trace, maximum absolute error", delta)


if __name__ == "__main__":
    check_rotations()
    check_transform()
    check_sector_sampling()
