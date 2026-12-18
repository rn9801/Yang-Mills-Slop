"""Finite tests for the pressure identities and time mesh in Section 86.

The example is a periodic massive Gaussian determinant. It has computable
transfers in all three directions and does not sample a Wilson integral.
"""
from fractions import Fraction
from math import ceil, comb, log, exp
import numpy as np


def frequencies(short, width):
    k = 2 * np.sin(np.pi * np.arange(short) / short)
    p = 2 * np.sin(np.pi * np.arange(width) / width)
    return 2 * np.arcsinh(np.sqrt(.4**2 + k[:, None]**2 + p[None, :]**2) / 2)


def test_strip():
    for short in (5, 8, 13):
        pressure = -frequencies(short, 2048).sum() / (2 * 2048)

        def log_trace(t, w):
            return -np.log1p(-np.exp(-t * frequencies(short, w))).sum()

        def excess(t, w):
            return log_trace(t, w) - t * (frequencies(short, w).sum() / 2 + w * pressure)

        def defect(t, w):
            return 2 * log_trace(t, w) - log_trace(2 * t, w)

        for t in (3, 7, 12, 16):
            for w in (t, t + 1, 2*t, 5*t):
                assert abs(excess(t, w) - excess(w, t)) < 1e-10
                correction = excess(t, w) - log_trace(t, w)
                assert -1e-10 <= correction <= excess(3*t, w) / 3 + 1e-10
                assert abs(2*excess(t, w) - excess(t, 2*w) - defect(w, t)) < 1e-10
            lhs = 4*excess(t, t) - excess(2*t, 2*t)
            assert abs(lhs - 2*defect(t, t) - defect(t, 2*t)) < 1e-10
            y = np.expm1(defect(t, 2*t))
            if y <= .15:
                def f(x):
                    return x*x/(2-x*x)
                next_bound = f((1+y)**2 * (1+f(y)) - 1)
                assert np.expm1(defect(2*t, 4*t)) <= next_bound + 1e-13
    print("PASS  pressure with one side fixed, rotated traces and spatial doubling")


def test_mesh():
    # Integer units of the mesh. Include the odd-short-side rounding case.
    for s in range(3, 56):
        for v in range(s, 80*s):
            j = (2*v // s).bit_length() - 1
            u = v // (1 << j)
            if 2*u < s:
                if j == 1:
                    assert v == s
                    continue
                j -= 1
                u = v // (1 << j)
            assert s <= 2*u <= 2*s and j >= 1
            assert 0 <= v - (u << j) < (1 << j)
            assert s * (v - (u << j)) <= 2*v
    print("PASS  dyadic comparison with both parities and non-dyadic endpoints")


def test_bernstein():
    for a in (Fraction(1, 7), Fraction(3, 8), Fraction(9, 10)):
        theta = a * ceil(1 / a)
        assert 1 <= theta < 2 and (theta / a).denominator == 1
        for D in (5, 13, 26):
            threshold = 1.3
            coeffs = [0] * (D+1)
            selected = [j for j in range(1, D+1) if -log(j/D) <= theta*threshold]
            for j in selected:
                for k in range(D-j+1):
                    coeffs[j+k] += comb(D, j) * comb(D-j, k) * (-1)**k
            assert sum(map(abs, coeffs)) <= 3**D
            assert all(c == 0 or i >= D * exp(-2*threshold) for i, c in enumerate(coeffs))
            for x in (Fraction(1, 8), Fraction(3, 7), Fraction(9, 10)):
                direct = sum(comb(D, j)*x**j*(1-x)**(D-j) for j in selected)
                powers = sum(c*x**i for i, c in enumerate(coeffs))
                assert 0 <= direct == powers <= 1
    print("PASS  rescaled Bernstein indicators and exact trace coefficients")


if __name__ == "__main__":
    test_strip()
    test_mesh()
    test_bernstein()
