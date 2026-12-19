"""Fixed-separation, large-mass expansion for a polygonal Higgs line.

The return chord goes from the last vertex to the first. Geometry and
loop polynomials are rational. Chord weights and the final coefficient
use floating-point arithmetic. The expansion is for the ratio of the
line to the free kernel at the same effective squared mass s.
"""
from __future__ import annotations

import argparse
import json
from dataclasses import dataclass
from decimal import Decimal
from fractions import Fraction as Q
from math import atan2, fsum, hypot, pi, sin, sqrt

from areas import Expression, format_formula, polygon_lasso, rational, value


@dataclass(frozen=True)
class Contact:
    """One traversal of the return chord on the fractional interval [a,b]."""
    a: Q
    b: Q
    sign: int
    first: Expression
    second: Expression


def weight(a, b):
    """Integral of sqrt(u*(1-u)) between 0 <= a <= b <= 1."""
    if not 0 <= a <= b <= 1:
        raise ValueError("the interval must lie in the unit chord")
    if a == b:
        return 0.
    # Write u = sin(theta)^2. Compute the difference of angles via
    # rationalization, avoiding cancellation for short intervals.
    total_sine = sqrt(b*(1-a)) + sqrt(a*(1-b))
    cosine = sqrt(a*b) + sqrt((1-a)*(1-b))
    angle = 2*atan2(float(b-a)/total_sine, cosine)
    diff = angle - sin(angle)
    if angle < .01:
        diff = angle**3*(1/6 - angle**2/120 + angle**4/5040)
    return (diff + 2*total_sine**2*sin(angle))/8


def chord_data(vertices):
    """Return chord length, closed-loop formula and signed split loops."""
    points = [(rational(x), rational(y)) for x, y in vertices]
    if len(points) < 2 or points[0] == points[-1]:
        raise ValueError("a path needs two distinct endpoints")
    x, y = points[0], points[-1]
    dx, dy = x[0]-y[0], x[1]-y[1]

    def position(p):
        u, v = p[0]-y[0], p[1]-y[1]
        if dx*v != dy*u:
            return None
        return u/dx if dx else v/dy

    contacts = []
    for i, (p, q) in enumerate(zip(points, points[1:])):
        left, right = position(p), position(q)
        if left is None or right is None:
            continue
        a = max(Q(0), min(left, right))
        b = min(Q(1), max(left, right))
        if a >= b:
            continue
        # Moving the split along this occurrence preserves both traces
        # by cyclicity and retracing, even across other chord intersections.
        mid = (a+b)/2
        split = (y[0]+mid*dx, y[1]+mid*dy)
        first = polygon_lasso([split] + points[i+1:]).formula()
        second = polygon_lasso(points[:i+1] + [split]).formula()
        contacts.append(Contact(a, b, 1 if left < right else -1, first, second))
    return hypot(dx, dy), polygon_lasso(points).formula(), contacts


def coefficient(d, contacts, alpha):
    """Coefficient of s^(-1/4) in the line divided by the free kernel."""
    alpha = rational(alpha)
    if alpha < 0:
        raise ValueError("alpha must be nonnegative")
    total = fsum(c.sign * weight(c.a, c.b) * float(value(c.first, alpha))
                 * float(value(c.second, alpha)) for c in contacts)
    return float(alpha)*sqrt(d/(2*pi))*d*total


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--path", required=True, help="JSON list of vertices in path order.")
    cli.add_argument("--alpha", required=True, help="Area coupling.")
    args = cli.parse_args()
    try:
        d, closed, contacts = chord_data(json.loads(args.path, parse_float=Decimal))
        lead = value(closed, args.alpha, 18)
        first = coefficient(d, contacts, args.alpha)
        print(f"Chord length = {d:.12g}")
        print("Phi(alpha) =", format_formula(closed))
        print("Shared segments =", len(contacts))
        for c in contacts:
            print(f"  [{c.a}, {c.b}] {c.sign:+d} * ({format_formula(c.first)})"
                  f" * ({format_formula(c.second)})")
        print("Leading ratio =", lead)
        print(f"Coefficient of s^(-1/4) = {first:.12g}")
    except (TypeError, ValueError, ArithmeticError, RecursionError) as err:
        cli.error(str(err))


if __name__ == "__main__":
    main()
