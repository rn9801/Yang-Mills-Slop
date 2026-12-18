"""Doublet covariance transport in one color and the weighted walk bound."""
from itertools import product
import numpy as np

rng = np.random.default_rng(191011)


def star(a):
    return a.conj().T


def fiber(L, p, r, kappa):
    # Restrict to a coarse Fourier wave and all its fine aliases.
    aliases = (p + 2*np.pi*np.array(list(product(range(L), repeat=3))))/L
    delta = np.expm1(1j*aliases)
    coarse = np.expm1(1j*p).reshape(3, 1)
    centered = np.arange(L) - L//2
    q0 = np.exp(1j*aliases[:, :, None]*centered).mean(axis=2).prod(axis=1)**6/L**1.5
    line = np.exp(1j*aliases[:, :, None]*np.arange(L)).sum(axis=2)
    np.testing.assert_allclose(line*delta, np.broadcast_to(coarse.T, delta.shape),
                               atol=2e-14)
    cov = np.zeros((3, 3), dtype=complex)
    schur = np.zeros((4, 4), dtype=complex)
    for w, a, d in zip(q0, line, delta):
        # Forward-gradient phase convention on the initial vertex of a bond.
        grad = d.reshape(3, 1)
        lap = np.vdot(d, d).real
        h = (lap+r*r)*np.eye(3) - grad@star(grad)
        c = (np.eye(3) + grad@star(grad)/(r*r))/(lap+r*r)
        np.testing.assert_allclose(h@c, np.eye(3), atol=5e-12)
        q = w*np.diag(a)
        cov += q@c@star(q)/L
        # Include a general frame derivative, shared by the two predictions.
        frame = rng.normal(size=(1, 3)) + 1j*rng.normal(size=(1, 3))
        m = np.vstack((q + coarse@frame, -L*r*frame))
        schur += m@np.linalg.solve(L*h, star(m))
    # Both real and imaginary scalar noise have precision kappa.
    schur += np.eye(4)/kappa
    cov += (np.eye(3) + coarse@star(coarse)/(L*r)**2)/kappa
    rotate = np.hstack((np.eye(3), coarse/(L*r)))
    actual = rotate@schur@star(rotate)
    np.testing.assert_allclose(actual, cov, atol=2e-10, rtol=4e-11)
    print("PASS  frame derivative cancellation and longitudinal noise", L, p)


def weighted_walk(n, mass, loss):
    p = 2*np.pi*np.fft.fftfreq(n)
    lap = 4*np.sin(p/2)**2
    grid = lap[:, None, None] + lap[None, :, None] + lap[None, None, :]
    kernel = np.fft.ifftn(1/(grid+mass**2)).real
    assert kernel.min() > -1.e-14
    distance = np.abs(np.fft.fftfreq(n)*n)
    d = np.maximum(np.maximum(distance[:, None, None], distance[None, :, None]),
                   distance[None, None, :])
    gamma = (1-loss)*2*np.arcsinh(mass/2)
    bound = 6/(mass**2-4*np.sinh(gamma/2)**2)
    value = np.sum(np.abs(kernel)*np.exp(gamma*d))
    assert value <= bound <= 6/(loss*mass**2)
    print(f"PASS  weighted sum {value:.6g} below {bound:.6g} on {n}^3")


if __name__ == '__main__':
    for L in (3, 5):
        for p in (np.zeros(3), np.array([.1, -.4, .07]), np.array([.3, 2., 2.99])):
            fiber(L, p, .18, 1.3)
    for mass in (.15, .31, .56):
        weighted_walk(40, mass, .12)
