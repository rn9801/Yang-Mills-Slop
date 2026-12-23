"""Finite tests for the local UV comparison arguments. Run with Python and NumPy.

These checks concern algebra, normalisations and the stated majorants.
They cannot test uniform analytic bounds or convergence in infinite volume.
"""
from fractions import Fraction as Q
from itertools import product
from math import comb, exp, factorial, log, prod

import numpy as np


def occupied_sets():
    # Repeated labels collapse to a single occupied set. A contribution with
    # only the mark has empty support and survives exactly once.
    weights = {}
    for length in range(5):
        for word in product(range(5), repeat=length):
            key = frozenset(word)
            weight = Q((-1) ** (sum(word) + length), factorial(length) * 11**length)
            weights[key] = weights.get(key, 0) + weight
    sets = [frozenset(i for i in range(5) if bits & (1 << i)) for bits in range(32)]
    values = {s: sum(x for t, x in weights.items() if t <= s) for s in sets}
    for s in sets:
        recovered = sum((-1) ** (len(s) - len(t)) * x for t, x in values.items() if t <= s)
        assert recovered == weights.get(s, 0)


def cell_products():
    # Exact truncated product moments for independent centred signs.
    for a, k in product([Q(1, 2), Q(1, 4), Q(1, 8)], range(1, 5)):
        t = a*a
        size = int(1/t)
        moment = sum((-1)**j * comb(2*k, j)
                     * (((1-t)**j + (1+t)**j)/2)**size for j in range(2*k+1))
        upper = sum((4**k * size)**b * t**max(2*b, 2*k)/factorial(b)
                    for b in range(1, size+1))
        assert 0 <= moment <= upper


def ward_vertex():
    # Plane-wave response of both oriented endpoints of a single link.
    # This checks the phase in the integrand, not the infinite-plane Ward sum.
    for size in [8, 16, 32]:
        x = np.indices((size, size)).reshape(2, -1)
        a = 1/size
        for coord, m, n in product(range(2), [1, size//2-1, -size//2], [0, 1, -3]):
            p = 2*np.pi*np.array([n, n+1])
            k = 2*np.pi*np.array([m, -m])
            link = np.exp(1j*a*(p @ x)).reshape(size, size)
            wave = np.exp(1j*a*(k @ x)).reshape(size, size)
            out = (np.roll(link*wave, 1, axis=coord)
                   - link*np.roll(wave, -1, axis=coord))/a
            symbol = (np.exp(-1j*a*(k+p)[coord])-np.exp(1j*a*k[coord]))/a
            np.testing.assert_allclose(out, symbol*link*wave, atol=2e-11)


def restricted_affine_comparison():
    # The same physical field can correspond to different positions inside
    # the Gaussian balls. Check the shell containment and the density split.
    rng = np.random.default_rng(481)
    missed = 0
    for d in [3, 6, 12, 21]:
        for _ in range(40):
            g = 0.15
            radius = 2.
            a = rng.normal(size=(d, d))/d
            a = g*(a @ a.T + np.eye(d))
            b = a + 0.002*np.eye(d)
            u = rng.normal(size=d)*0.003
            samples = rng.normal(size=(d//3, 3, 100))
            samples /= np.linalg.norm(samples, axis=1, keepdims=True)
            samples *= radius*rng.uniform(0.2, 1, size=(d//3, 1, 100))
            z = samples.reshape(d, -1)
            other = np.linalg.solve(b, a @ z - u[:, None])
            displacement = (np.linalg.norm(b-a, 2)*np.linalg.norm(z, axis=0)
                            + np.linalg.norm(u))/g
            exits = np.linalg.norm(other.reshape(samples.shape), axis=1) > radius
            missed += np.count_nonzero(exits)
            shell = np.linalg.norm(samples, axis=1) >= radius-displacement[None, :]
            assert not np.any(exits & ~shell)
            delta = abs(np.linalg.slogdet(b)[1] - np.linalg.slogdet(a)[1])
            assert delta <= d*np.linalg.norm(b-a, 2)/g + 1e-12
    assert missed > 0


def propagation():
    for n, theta in product(range(4, 45), [Q(1, 5), Q(1, 4), Q(7, 10)]):
        for b in {1, n//2, n-1}:
            defects = {j: (1+j)**3 * theta**(n-j) for j in range(1, b+1)}
            error = Q(2)
            for j in range(b, 0, -1):
                error = error/4 + defects[j]
            assert error == Q(2, 4**b) + sum(v/4**(j-1) for j, v in defects.items())
        L = 9
        total = sum((1+j)**3 * Q(1, L**j)*theta**(n-1-j) for j in range(n))
        x = 1/(L*theta)
        assert total <= theta**(n-1)*(1+4*x+x*x)/(1-x)**4
    for A, L, theta in product([1, 9, 137], [3, 33], [.3, .95]):
        alpha = -log(theta)/(2*(A*log(L)/2-log(theta)))
        assert 0 < alpha < 1 and exp(A*alpha*log(L)/2)*theta**(1-alpha) < 1


if __name__ == "__main__":
    for check in [occupied_sets, cell_products, ward_vertex, restricted_affine_comparison, propagation]:
        check()
        print("PASS", check.__name__)
