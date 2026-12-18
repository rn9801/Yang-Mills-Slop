"""Check the twisted transfer determinant using a position-space color Laplacian."""
from itertools import product
from math import gcd
import numpy as np
from numpy.testing import assert_allclose
from scipy.linalg import null_space


def generators(p, b, a1, a2):
    z = np.exp(2j * np.pi / p)
    clock = np.diag(z ** (b * np.arange(p)))
    shift = np.roll(np.eye(p), 1, axis=0)
    clock *= np.linalg.det(clock) ** (-1 / p)
    shift = shift * complex(np.linalg.det(shift)) ** (-1 / p)
    inv = pow(b, -1, p)
    time = (np.linalg.matrix_power(clock, inv * a2)
            @ np.linalg.matrix_power(shift, -inv * a1))
    hol = [time, clock, shift]
    for i, j, a in ((0, 1, a1), (0, 2, a2), (1, 2, b)):
        assert_allclose(hol[i] @ hol[j], z**a * hol[j] @ hol[i], atol=2e-13)
    return hol


def logdet(periods, hol):
    p = len(hol[0])
    traceless = null_space(np.eye(p).reshape(1, -1))
    m = p**2 - 1
    adj = [traceless.T @ np.kron(g, g.conj()) @ traceless for g in hol]
    lap = 6 * np.eye(m * np.prod(periods), dtype=complex)
    for x in np.ndindex(*periods):
        start = m * np.ravel_multi_index(x, periods)
        row = slice(start, start + m)
        for i, n in enumerate(periods):
            y = list(x)
            y[i] = (y[i] + 1) % n
            stop = m * np.ravel_multi_index(y, periods)
            col = slice(stop, stop + m)
            edge = adj[i] if y[i] == 0 else np.eye(m)
            lap[row, col] -= edge
            lap[col, row] -= edge.conj().T
    return 2 * np.log(np.diag(np.linalg.cholesky(lap)).real).sum()


def thermal(p, b, a1, a2, k, v, w):
    total = 0.0
    for i, j in product(range(p * v), range(p * w)):
        if i % p == 0 and j % p == 0:
            continue
        q1, q2 = np.pi * i / (p * v), np.pi * j / (p * w)
        alpha = 2 * np.arcsinh(np.hypot(np.sin(q1), np.sin(q2)))
        phase = 2j * np.pi * pow(b, -1, p) * (a2 * i - a1 * j) / p
        total -= np.log(abs(1 - np.exp(-k * alpha + phase)))
    return total


def gamma4(p):
    return max(4 * (p - 1), p * p - 1)


def main():
    for p in range(2, 65):
        for i in range(1, p):
            assert gamma4(p) >= 4 + gamma4(i) + gamma4(p - i)
    for p, b in [(2, 1), (3, 2), (4, 3), (5, 2), (6, 5)]:
        assert gcd(p, b) == 1
        v, w, k = 2, 3, 3
        ref = logdet((1, v, w), generators(p, b, 0, 0))
        base = thermal(p, b, 0, 0, 1, v, w)
        for a1, a2 in ((0, 0), (0, 1), (1, p - 1)):
            val = logdet((k, v, w), generators(p, b, a1, a2))
            assert_allclose(-(val - k * ref) / 2,
                            thermal(p, b, a1, a2, k, v, w) - k * base,
                            atol=5e-11, rtol=0)
        traces = np.array([[np.exp(thermal(p, b, i, j, k, v, w))
                            for i in range(p)] for j in range(p)])
        coeff = np.fft.fft2(traces) / p**2
        assert_allclose(coeff.imag, 0, atol=1e-11)
        assert coeff.real.min() > 0
        print(f"SU({p}), b={b}  determinant and {p**2} electric weights passed")


if __name__ == "__main__":
    main()
