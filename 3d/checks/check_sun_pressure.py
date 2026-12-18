"""Transfer purity and local SU(q-1) decompositions on finite examples.

The rational inequalities bracket a sufficient threshold. The matrices
here are test examples, not partition functions of the continuum theory.
"""
from fractions import Fraction as F
from itertools import combinations_with_replacement

import numpy as np
from numpy.testing import assert_allclose
from scipy.linalg import block_diag, expm

from check_sun_energy import mark, norm, star, su, normal


def defect(s):
    return F(sum(s)**2, sum(v*v for v in s)) - 1


def time(x):
    assert x*x < 2
    return x*x / (2-x*x)


def space(x):
    return (1+x)**2 * (1+time(x))-1


def recur(x):
    return time(space(space(x)))


def purity_test():
    low, high = F(7878, 100000), F(7879, 100000)
    assert recur(low) < low < high < recur(high)
    total = 0
    for s in combinations_with_replacement(range(13), 4):
        if not s[-1]:
            continue
        x = defect(s)
        if x*x < 2:
            bound = time(x)
            actual = defect([v*v for v in s])
            assert actual <= bound
            assert (actual == bound) == (s[1] == 0)
            total += 1
    for _ in range(50):
        m = (low+high)/2
        if recur(m) < m:
            low = m
        else:
            high = m
    print(f"Transfer doubling, {total} rational tests. Fixed point {float(low):.13f}")


def tangent_checks(q):
    # Embedded projection, gauge covariance and link reversal.
    for _ in range(10):
        V = su(q-1)
        R = block_diag(1, V)
        K = block_diag(0, mark(V))
        extra = mark(R)-K
        assert_allclose(norm(mark(R))**2, norm(K)**2+norm(extra)**2, atol=1.e-14)
        assert_allclose(norm(extra)**2,
                        np.trace(V).imag**2/(2*q*(q-1)), atol=1.e-14)
        W = block_diag(1, su(q-1))
        assert_allclose(W @ extra @ star(W), extra, atol=1.e-14)
        C = mark(normal((q, q)))
        B = (C - block_diag(0, mark(C[1:, 1:]))) / 10
        assert_allclose(star(expm(B) @ R),
                        expm(-star(R) @ B @ R) @ star(R), atol=2.e-14)
        assert_allclose(mark(B[1:, 1:]), 0., atol=1.e-14)
        assert norm(B) <= np.linalg.norm(B[:, 0]) + 1.e-14
        A = mark(normal((q-1, q-1)))
        A /= norm(A)
        # The trace of the linear Lie component is zero.
        for t in (.08, .04, .02):
            Y = expm(t*A)
            assert abs(np.trace(Y).imag) <= t**3
    print(f"SU({q}) link chart, inverse and residual projection passed")


if __name__ == "__main__":
    purity_test()
    for size in (3, 4, 5, 8):
        tangent_checks(size)
