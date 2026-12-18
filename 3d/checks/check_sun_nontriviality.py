#!/usr/bin/env python3
"""Finite diagnostics for the general-rank nontriviality tests.

The current calculation takes the small-support limit of the three
profiles. The scalar calculation replaces the unit bump by a point in
each squared length and uses a few low orders for numerical stability.
The estimates for smooth probes and arbitrarily high fixed orders are
analytical in the manuscript.
"""

from itertools import product
from math import comb, exp, fsum, pi, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.special import k0, roots_legendre


def integrate_radial(integrand):
    value, error = quad(integrand, 0, np.inf, epsabs=1e-14, epsrel=2e-13)
    assert error < 1e-11 * max(value, 1.0)
    return value


def current_check(rank, distance=1.0):
    """Compare reflected curl and mixed coefficients in two representations."""
    alpha_q = rank / (2.0 * (rank - 1))
    mass = 1.0 / sqrt(alpha_q)

    def kernel(d):
        return exp(-mass * d) / (4 * pi * alpha_q * d)

    def minus_gradient(d):
        return (mass + 1.0 / d) * kernel(d)

    def omega(p):
        return sqrt(p**2 + mass**2)

    def spectral_pair(p):
        w = omega(p)
        return p * exp(-2 * distance * w) * (mass**2 + p**2 / 2) / (
            4 * pi * alpha_q * w
        )

    def spectral_gradient(p):
        return p * exp(-distance * omega(p)) / (4 * pi * alpha_q)

    diameter = 2 * distance
    pair_real = mass**2 * kernel(diameter) + minus_gradient(diameter) / diameter
    pair_fourier = integrate_radial(spectral_pair)
    mixed_real = -4 * minus_gradient(distance) ** 2
    mixed_fourier = -4 * integrate_radial(spectral_gradient) ** 2
    assert pair_real > 0 and mixed_real < 0
    np.testing.assert_allclose(
        (pair_real, mixed_real), (pair_fourier, mixed_fourier), rtol=1e-11, atol=0
    )
    print(f"q={rank:>2}   reflected current {pair_real:.12g}   bulk mixed {mixed_real:.12g}")


def simplex_grid(count):
    """Gauss nodes on u_1 + u_2 + u_3 = 1 with u_i > 0."""
    points, weights = roots_legendre(count)
    points = 0.5 * (points + 1)
    weights = 0.5 * weights
    x, y = np.meshgrid(points, points, indexing="ij")
    jacobian = 1 - x
    u = np.stack((x, jacobian * y, jacobian * (1 - y)))
    symmetric = (1 - (u**2).sum(axis=0)) / 2
    measure = jacobian * weights[:, None] * weights[None, :]
    np.testing.assert_allclose(measure.sum(), 0.5, rtol=2e-14, atol=0)
    return u, symmetric, measure


def bulk_check(alpha=1.0, base_squared=1.5):
    """Compare signed finite differences and positive heat kernel quadrature.

    With t_i = tau u_i, sum u_i = 1, let S = u_1 u_2 + u_2 u_3 + u_3 u_1.
    The common vertex integration gives (4 pi)^(-3) S^(-3/2) d tau/tau du.
    Integrating in tau gives 2 K_0(alpha sqrt(sum_i u_i d_i^2 / S)).
    We can instead take finite differences inside the tau integration.
    """
    print("Three independent differences in squared side lengths")
    orders = (1, 2, 3)
    assert sqrt(base_squared + max(orders)) < 2 * sqrt(base_squared)
    u, symmetric, measure = simplex_grid(80)
    weight = measure / ((4 * pi) ** 3 * symmetric**1.5)
    time_nodes, time_weights = roots_legendre(240)
    positive = {p: 0.0 for p in orders}
    for s, ds in zip(12 * time_nodes, 12 * time_weights):
        tau = exp(s)
        common = 1 / (4 * tau * symmetric)
        c = u * common
        differences = (-np.expm1(-c)).prod(axis=0)
        density = ds * weight * np.exp(-alpha**2 * tau - base_squared * common)
        for p in orders:
            positive[p] += (density * differences**p).sum()

    # Evaluate the Bessel formula with an independent spatial quadrature.
    u, symmetric, measure = simplex_grid(104)
    weight = 2 * measure / ((4 * pi) ** 3 * symmetric**1.5)

    def signed_term(shifts, degree):
        squared = base_squared + np.array(shifts)
        sign = (-1) ** sum(shifts)
        coefficient = sign * np.prod([comb(degree, j) for j in shifts])
        argument = alpha * np.sqrt(
            np.einsum("i,ijk->jk", squared, u) / symmetric
        )
        value = (weight * k0(argument)).sum()
        # A product of two kernels omits the first edge.
        d2, d3 = np.sqrt(squared[1:])
        endpoints = exp(-alpha * (d2 + d3)) / ((4 * pi) ** 2 * d2 * d3)
        return coefficient * value, coefficient * endpoints

    for p in orders:
        terms = [
            signed_term(shifts, p)
            for shifts in product(range(p + 1), repeat=3)
        ]
        signed = fsum(value for value, _ in terms)
        endpoints = fsum(value for _, value in terms)
        assert abs(endpoints) < 1e-16 and signed > 0
        np.testing.assert_allclose(signed, positive[p], rtol=2e-6, atol=0)
        print(
            f"p={p}   signed {signed:.12g}   positive {positive[p]:.12g}"
            f"   two-edge term {endpoints:.3g}"
        )


if __name__ == "__main__":
    for q in (2, 3, 4, 8):
        current_check(q)
    bulk_check()
