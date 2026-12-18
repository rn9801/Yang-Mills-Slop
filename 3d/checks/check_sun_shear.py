"""Free curvature contractions for the local stress, without a mass hypothesis.

The first test uses an unblocked unit Wilson metric. Integrate out the
temporal momentum exactly, then use Gauss-Legendre quadrature in the
remaining directions. A second calculation enumerates the connected
pairings of two or three normal-ordered quadratic forms. Neither checks
the interacting measure or the propagation of ultraviolet errors.
"""
from itertools import product
from math import factorial, pi

import numpy as np
from numpy.testing import assert_allclose
from scipy.integrate import quad
from scipy.special import roots_legendre


def axial_kernel(distance, order):
    """Dual curl covariance on the infinite cubic lattice at positive time."""
    nodes, weights = roots_legendre(order)
    # Square the radial parameter in each direction to resolve the origin.
    parameter = 0.5*(nodes+1)
    p = pi*parameter**2
    w = weights * parameter
    # Forward derivative multiplier. Average each spatial sign.
    u = 4.0 * np.sin(0.5*p)**2
    x, y = u[:, None], u[None, :]
    decay = 2*np.arcsinh(0.5*np.sqrt(x+y))
    measure = (w[:, None]*w[None, :]*np.exp(-distance*decay)
               / (2*np.sinh(decay)))
    # Integrals of exp(i k t)/(A + 2 - 2 cos k) are geometric for t>=0.
    # The I term in the projector has zero kernel at positive t.
    output = np.zeros((3, 3))
    output[0, 0] = -np.sum(measure*x)
    output[1, 1] = -np.sum(measure*y)
    output[2, 2] = np.sum(measure*(x+y))
    output[0, 1] = output[1, 0] = -np.sum(measure*x*y/4)
    for i, term in enumerate((x, y)):
        output[i, 2] = np.sum(measure*term*np.expm1(-decay)/2)
        output[2, i] = np.sum(measure*term*np.expm1(decay)/2)
    return output


def wick(slots, propagator):
    """Pair all remaining legs with the constraint of no internal pair."""
    if not slots:
        return 1.0
    (time, index, color), *rest = slots
    result = 0.0
    for k, (other, component, other_color) in enumerate(rest):
        if time == other or color != other_color:
            continue
        value = propagator[other-time][index, component]
        result += value*wick(rest[:k]+rest[k+1:], propagator)
    return result


def evaluate(components, kernel, colors):
    total = 0.0
    for assignment in product(range(colors), repeat=len(components)):
        slots = [(j, axis, assignment[j])
                 for j, pair in enumerate(components) for axis in pair]
        total += wick(slots, kernel)
    return total


def contractions(one, two, m):
    matrix = {1: one, 2: two, -1: one.T, -2: two.T}
    pair = evaluate([(0, 1), (0, 1)], matrix, m)
    triple = evaluate([(0, 1), (0, 2), (1, 2)], matrix, m)
    return pair/m, triple/m


def main():
    target = np.diag([-1., -1., 2.])
    for q in (3, 4):
        assert_allclose(contractions(target, target/8, q*(q-2)), [1, .25])
    print("axial lattice covariance with factor 4*pi*D^3 per contraction")
    print("   D      pair / color        triple / color")
    for distance in (8, 16, 32, 64, 128):
        scale = 4*pi*distance**3
        one, two = [scale*axial_kernel(k*distance, 240) for k in (1, 2)]
        assert_allclose(one, scale*axial_kernel(distance, 180), atol=2e-9, rtol=1e-10)
        assert_allclose(two, scale*axial_kernel(2*distance, 180), atol=2e-9, rtol=1e-10)
        assert_allclose(np.trace(one), 0., atol=1e-11)
        pair, triple = contractions(one, two, 3)
        print(f"{distance:4d}    {pair:14.9f}        {triple:14.9f}")
        assert abs(pair-1) < 10/distance**2
        assert abs(triple-.25) < 4/distance**2
        assert np.max(np.abs(one-target)) < 5/distance
    for k in range(9):
        value = quad(lambda x: 4**6 / factorial(5) * x**5
                     * np.exp(-(4+k)*x), 0, np.inf)[0]
        assert_allclose(value, (4/(4+k))**6, atol=1e-11)
    print('PASS  Shear pair, connected triangle and scaled time moments')


if __name__ == '__main__':
    main()
