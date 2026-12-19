"""Quadrature for the large-mass expansion of a straight Higgs-ended line.

d is the distance measured in units of 1/sqrt(s). The physical endpoints
are d/sqrt(s) apart. The answer through order 1/s is an asymptotic
approximation. Its truncation error is separate from quadrature error.
"""
from __future__ import annotations

import argparse
from math import atan, expm1, hypot, inf, isfinite, lgamma, log, pi, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.special import k0, k1

C_Q = 1/6 + (2*np.euler_gamma + log(64/pi)
             + 2*(lgamma(.75)-lgamma(.25)))/(4*pi)
C_POL = C_Q + (3-np.euler_gamma-log(32))/(4*pi)


def _distance(d):
    if not isfinite(d) or d < 0:
        raise ValueError("d must be a finite, nonnegative distance")


def heat_loss(d):
    """P(d) = a_1(constant) - a_1(straight), at unit duration."""
    _distance(d)
    if not d:
        return 0.
    a = d*d/4

    def integrand(r):
        return -expm1(-a*r*r)*atan(1/r)/(r*r)

    # Resolve the two changes in scale near r = 1 and r = 2/d.
    split = min(1., 2/d)
    return sum(quad(integrand, l, r, epsabs=1e-13, epsrel=1e-11, limit=180)[0]
               for l, r in [(0., split), (split, inf)])/(2*pi)


def heat_coefficient(d):
    """First coupling coefficient a_1 in the unit-time bridge formula."""
    return C_POL - 1/(4*pi) - heat_loss(d)


def line_loss(d):
    """The positive integral J_*(d) in the straight-line mass expansion."""
    _distance(d)
    if not d:
        return 0.
    g = d*k1(d)
    b = k0(d)

    def integrand(r):
        u = r*r
        if u*max(1., d) < 2e-5:
            # g'(d) = -d*K0(d). Expand in u to avoid loss of precision.
            diff_over_u = d*d*(b/2 - g*u/8 + (2*g+d*d*b)*u*u/48)
        else:
            other = d*hypot(1., r)
            diff_over_u = (g-other*k1(other))/u
        return diff_over_u*atan(1/r)

    return quad(integrand, 0., inf, epsabs=1e-13, epsrel=1e-10, limit=180)[0]/(2*pi)


def expansion(d, s, alpha):
    """Return the free term and the first additive correction separately."""
    _distance(d)
    if not d:
        raise ValueError("the line requires distinct endpoints")
    if not isfinite(s) or s <= 0 or not isfinite(alpha) or alpha < 0:
        raise ValueError("use a positive squared mass and nonnegative coupling")
    free = k0(d)/(2*pi)
    bracket = (d*k1(d)*(C_POL + (log(2*s/d)-1)/(4*pi))
               - free/2 - line_loss(d))
    return free, alpha*bracket/(4*pi*s)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--d", type=float, required=True, help="Scaled distance d.")
    cli.add_argument("--s", type=float, required=True, help="Effective squared mass.")
    cli.add_argument("--alpha", type=float, required=True, help="Area coupling.")
    args = cli.parse_args()
    try:
        free, first = expansion(args.d, args.s, args.alpha)
        print(f"Physical distance = {args.d/sqrt(args.s):.12g}")
        print(f"Unit-time a_1 = {heat_coefficient(args.d):.12g}")
        print(f"Free line = {free:.12g}")
        print(f"First correction = {first:.12g}")
        print(f"Large-s approximation = {free+first:.12g}")
    except (ValueError, ArithmeticError) as err:
        cli.error(str(err))


if __name__ == "__main__":
    main()
