"""Algebraic tests of the positive heat representation in sun_wick.tex."""
from math import comb, pi
from fractions import Fraction
import itertools

import numpy as np
from numpy.testing import assert_allclose


def check_difference():
    # On squared lengths, orientation-averaged contractions with a missing
    # edge have polynomial dependence. Work in exact rational arithmetic.
    for order in [1, 2, 5, 23, 40]:
        x = Fraction(127, 3)
        for degree in range(order):
            total = sum((-1)**j * comb(order, j) * (x+j)**degree
                        for j in range(order+1))
            assert total == 0
    print("PASS  Squared-length polynomial cancellation")


def check_kernel():
    # Fixed positive heat times and nondegenerate triangles. Compare the
    # explicit Gaussian convolution with direct Gauss-Hermite integration.
    nodes, weights = np.polynomial.hermite.hermgauss(10)
    indices = np.array(list(itertools.product(range(len(nodes)), repeat=3)))
    grid = nodes[indices]
    volume = weights[indices].prod(axis=1)
    rng = np.random.default_rng(20261218)
    for _ in range(32):
        t = rng.uniform(.15, 3., 3)
        y = rng.standard_normal((3, 3))
        d2 = np.sum((np.roll(y,1,axis=0)-np.roll(y,-1,axis=0))**2, axis=1)
        b = np.sum(1/t)
        c = t/(4*np.prod(t)*b)
        center = np.sum(y/t[:, None], axis=0)/b
        z = center+2*grid/np.sqrt(b)
        exponent = -np.sum((z[:, None, :]-y[None, :, :])**2
                           /(4*t[:, None]), axis=(1, 2))
        exponent += np.sum(grid*grid, axis=1)
        direct = np.dot(volume, np.exp(exponent))*(2/np.sqrt(b))**3
        direct *= np.prod(4*pi*t)**(-1.5)
        predicted = np.exp(-c @ d2)/(4*pi)**3/(np.prod(t)*b)**1.5
        assert_allclose(direct, predicted, rtol=2.e-13)
        # Compare the finite differences directly and in factored form.
        # A step scaled with c keeps the direct test well conditioned.
        for order in [1, 2, 4]:
            s = 1/np.min(c)
            value = sum((-1)**j*comb(order, j)*np.exp(-c*s*j)
                        for j in range(order+1))
            expected = (-np.expm1(-c*s))**order
            assert_allclose(value, expected, rtol=1.e-13)
            assert np.all(value > 0)
    print("PASS  Heat convolution, positive difference factors and vertex sign")


if __name__ == "__main__":
    check_difference()
    check_kernel()
