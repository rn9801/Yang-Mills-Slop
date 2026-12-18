"""Separated Gaussian curl contractions and an escaping mass atom."""
from itertools import product
from math import pi
import sympy as sp
import numpy as np
from scipy.integrate import quad


def pairings(xs):
    if not xs:
        yield []
        return
    for j in range(1, len(xs)):
        for tail in pairings(xs[1:j]+xs[j+1:]):
            yield [(xs[0], xs[j])] + tail


def curl(z):
    norm = np.linalg.norm(z)
    return (3*np.outer(z, z)/norm**2 - np.eye(3))/(4*pi*norm**3)


def cumulant(points):
    n = len(points)
    k = {(i, j): curl(points[i]-points[j]) for i in range(n)
         for j in range(n) if i != j}
    # With two or three degree-two insertions no internal lines is
    # equivalent to connectedness. One color circulates around the cycle.
    total = 0.
    for matching in pairings(list(range(2*n))):
        edges = [(a//2, b//2) for a, b in matching]
        if any(i == j for i, j in edges):
            continue
        for colors in product(range(3), repeat=n):
            total += np.prod([k[i, j][colors[i], colors[j]] for i, j in edges])
    result = np.eye(3)
    for i in range(n):
        result = result @ k[i, (i+1) % n]
    np.testing.assert_allclose(total, (2 if n == 2 else 8)*np.trace(result),
                               rtol=1.e-11, atol=1.e-15)
    return total


def contacts():
    t, u, a, b = sp.symbols('t u a b', positive=True)
    resolvent = 1/(t+u**2)
    poly = sp.series(resolvent, t, 1, 3).removeO()
    error = sp.factor(resolvent - poly)
    assert sp.simplify(error + (t-1)**3/((1+u**2)**3*(t+u**2))) == 0
    # Radial peak of mass a/b and weight 4/b^8.
    escaped = sp.limit((4*error/b**8).subs(u, a/b), b, 0)
    assert sp.simplify(escaped + 4*(t-1)**3/a**8) == 0
    print("PASS  contact from a heavy atom", escaped)


if __name__ == '__main__':
    pts = np.array([[0., 0., 0.], [0., 0., 1.], [0., 0., 2.]])
    np.testing.assert_allclose(cumulant(pts[:2])*(4*pi)**2, 12)
    np.testing.assert_allclose(cumulant(pts)*(4*pi)**3, 6)
    pts[1, :2] = [1.1, .65]
    np.testing.assert_allclose(cumulant(2*pts)*2**9, cumulant(pts))
    print("PASS  axial and off-axis curl contractions")
    for s in (1., 2., 5.):
        transform = quad(lambda u: np.exp(-s*u)*u**4/24, 0, np.inf)[0]
        np.testing.assert_allclose(s**5*transform, 1., atol=1.e-10)
    print("PASS  fifth-power Laplace moment")
    contacts()
