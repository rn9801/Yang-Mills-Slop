"""Finite dimensional checks of the pin and density forest identities.

This is a regression test, not a substitute for the analytic estimates.
Run from this directory with python3 check_pins.py. Only NumPy is used.
"""
from functools import lru_cache
from itertools import combinations, product
from math import exp, pi, sqrt

import numpy as np
from numpy.polynomial.legendre import leggauss


GROUPS = ((0, 1), (2, 3), (4, 5))
PAIRS = tuple(combinations(range(len(GROUPS)), 2))


def density(cov, sample):
    return (2 * pi) ** (-len(cov) / 2) * exp(
        -0.5 * (sample @ np.linalg.solve(cov, sample))
    ) / sqrt(np.linalg.det(cov))


def weighted_term(cov, sample, strengths, edges):
    """Evaluate specified mixed derivatives using coordinate ends."""
    interpolated = cov.copy()
    for ij, s in zip(PAIRS, strengths):
        gi, gj = (GROUPS[a] for a in ij)
        interpolated[np.ix_(gi, gj)] *= s
        interpolated[np.ix_(gj, gi)] *= s
    p = density(interpolated, sample)
    q = np.linalg.inv(interpolated)
    score = q @ sample

    @lru_cache(None)
    def hermite(coords):
        if not coords:
            return 1.0
        i, tail = coords[0], coords[1:]
        return score[i] * hermite(tail) - sum(
            q[i, j] * hermite(tail[:k] + tail[k + 1:])
            for k, j in enumerate(tail)
        )

    def options(ij):
        return product(*(GROUPS[i] for i in PAIRS[ij]))

    answer = 0.0
    for ends in product(*(options(ij) for ij in edges)):
        coordinates = tuple(x for edge in ends for x in edge)
        coeff = np.prod([cov[x, y] for x, y in ends])
        answer += coeff * hermite(coordinates)
    return p * answer


def forest_test(cov, sample, n=12):
    """All seven forests on three groups. Split each square at the minimum kink."""
    x, w = leggauss(n)
    nodes = tuple(zip((x + 1) / 2, w / 2))
    empty = weighted_term(cov, sample, (0., 0., 0.), ())
    check_product = np.prod(
        [density(cov[np.ix_(g, g)], sample[list(g)]) for g in GROUPS]
    )
    assert np.isclose(empty, check_product, rtol=1e-12, atol=1e-16)
    answer = empty
    for first in range(3):
        for u, weight_u in nodes:
            strengths = [0.0] * 3
            strengths[first] = u
            answer += weight_u * weighted_term(cov, sample, strengths, (first,))
            for second in range(3):
                if second == first:
                    continue
                for v, weight_v in nodes:
                    strengths = [u * v] * 3
                    strengths[first] = u
                    answer += weight_u * weight_v * u * weighted_term(
                        cov, sample, strengths, (first, second)
                    )
    return abs(answer / density(cov, sample) - 1.0)


def pin_test(cov, sample, ys):
    """Test conditioning on any subset of coordinates, even the empty and full sets."""
    ident = np.eye(len(cov))
    proj = ident[:, ys]
    other = [i for i in range(len(cov)) if i not in ys]
    active_proj = ident[:, other]
    y = proj.T @ sample
    c_yy = proj.T @ cov @ proj
    c_yy_inverse = np.linalg.inv(c_yy)
    mean = cov @ proj @ c_yy_inverse @ y
    cc = cov - cov @ proj @ c_yy_inverse @ proj.T @ cov
    h = np.linalg.inv(cov)
    residuals = [
        np.linalg.norm(h @ mean - proj @ c_yy_inverse @ y),
        np.linalg.norm(h @ cc @ h - (h - proj @ c_yy_inverse @ proj.T)),
    ]
    p_pin = density(c_yy, y)
    p_cond = density(active_proj.T @ cc @ active_proj, active_proj.T @ (sample - mean))
    residuals.append(abs(p_pin * p_cond / density(cov, sample) - 1))
    # Split off an arbitrary symmetric frozen term before minimizing the rest.
    h_f = 0.63 * proj.T @ h @ proj
    h_a = h - proj @ h_f @ proj.T
    beta = 0.5 * (y @ h_f @ y)
    min_remainder = 0.5 * (mean @ h_a @ mean)
    residuals.extend((
        np.linalg.norm(active_proj.T @ h_a @ mean),
        abs(beta - 0.5 * y @ c_yy_inverse @ y + min_remainder),
    ))
    return max(residuals)


def run_checks():
    rng = np.random.default_rng(47111)
    max_forest = 0.0
    max_pin = 0.0
    for _ in range(4):
        a = rng.normal(size=(6, 6))
        c = np.eye(6) + a @ a.T / 7
        # Two coordinates take the same clipped value. An identity conditional
        # on continuous pins must continue to hold at such special values.
        z = rng.normal(size=6)
        z[[1, 5]] = 0
        max_forest = max(max_forest, forest_test(c, z))
        for size in range(7):
            for ys in combinations(range(6), size):
                max_pin = max(max_pin, pin_test(c, z, list(ys)))
    print(f"Maximum relative error in the three-group forest identity {max_forest:.4g}")
    print(f"Maximum residual in conditioning and frozen-term cancellation {max_pin:.4g}")
    assert max_forest < 5e-10 and max_pin < 1e-11


if __name__ == "__main__":
    run_checks()
