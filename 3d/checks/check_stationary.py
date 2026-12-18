"""Exact arithmetic stress test of finite conditional germs.

The exercise concerns only the bookkeeping identities for one integration
coordinate. It tests a weight -1 insertion, an off-shell nonlinear mean,
a field-dependent width, a nonconstant Haar-like multiplier and a higher
mass. It is not evidence about spatial summability or the continuum limit.
"""
from fractions import Fraction as Q
from math import prod

ORDER = 7  # unmarked grade 9, marked grade 8 after multiplying mark by eta


class Polynomial(dict):
    """Keys are dilation, formal coupling and fluctuation exponents."""

    @staticmethod
    def constant(value):
        if isinstance(value, Polynomial):
            return value
        return Polynomial({(0, 0, 0): Q(value)}) if value else Polynomial()

    def __add__(self, other):
        out = Polynomial(self)
        for key, value in self.constant(other).items():
            out[key] = out.get(key, 0) + value
            if not out[key]:
                del out[key]
        return out

    __radd__ = __add__

    def __neg__(self):
        return Polynomial({k: -v for k, v in self.items()})

    def __sub__(self, other):
        return self + -other

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        out = {}
        for (n, i, k), u in self.items():
            for (m, j, l), v in self.constant(other).items():
                if n + m <= ORDER:
                    key = n + m, i + j, k + l
                    out[key] = out.get(key, 0) + u * v
        return Polynomial({k: v for k, v in out.items() if v})

    __rmul__ = __mul__

    def __pow__(self, n):
        assert n >= 0
        v = self.constant(1)
        for _ in range(n):
            v *= self
        return v

    def __truediv__(self, n):
        return self * Q(1, n)

    def exp(self):
        assert all(n > 0 for n, i, k in self)
        out = term = self.constant(1)
        for m in range(1, ORDER + 1):
            term = term * self / m
            out += term
        return out

    def log(self):
        delta = self - 1
        assert all(n > 0 for n, i, k in delta)
        out = self.constant(0)
        term = self.constant(-1)
        for m in range(1, ORDER + 1):
            term *= -delta
            out += term / m
        return out

    def gaussian(self):
        out = {}
        for (n, i, k), v in self.items():
            if k % 2 == 0:
                key = n, i, 0
                out[key] = out.get(key, 0) + v * prod(range(1, k, 2))
        return Polynomial({k: v for k, v in out.items() if v})

    def loop(self, j):
        return Polynomial({(n, 0, 0): v for (n, i, k), v in self.items()
                           if i == 2 * j - 2})

    def below(self, order):
        return Polynomial({k: v for k, v in self.items() if k[0] <= order})


eta = Polynomial({(1, 0, 0): Q(1)})
G = Polynomial({(0, 1, 0): Q(1)})
Z = Polynomial({(0, 0, 1): Q(1)})
inverse_G2 = Polynomial({(0, -2, 0): Q(1)})


def classical(x, high):
    # Actual prescribed variable b=eta, integrated variable a=eta*x.
    # Return S0(a,b)/eta^2.
    return ((x - 1)**2 / 2 + eta * (x**3 / 3 + x**2 / 2)
            + eta**2 * (x**4 / 4 + x**2 / 7)
            + high * eta**7 * x**9)


def quantum(x):
    # Incoming mass and Haar-like log term at index one.
    return -eta**2 * x**2 / 3 + eta**4 * x**4 / 90


def gaussian(shift, width, high=0):
    x = shift + width * G * Z
    residual = (inverse_G2 * classical(x, high) - Z**2 / 2
                + quantum(x) + G**2 * eta**4 * x**2 / 5)
    density = (-residual).exp() * width  # chart determinant
    normalization = density.gaussian()
    effective = -normalization.log()
    # Multiply the insertion by eta, accounting for w=eta^-1.
    marked = ((inverse_G2 * x**2 * density).gaussian()
              * (-normalization.log()).exp())
    return effective, marked


def stationary(high=0):
    x = Polynomial.constant(1)
    for _ in range(ORDER + 2):
        x = (1 - eta * (x**2 + x)
             - eta**2 * (x**3 + x * Q(2, 7)) - 9 * high * eta**7 * x**8)
    hessian = (1 + eta * (2 * x + 1) + eta**2 * (3 * x**2 + Q(2, 7))
               + 72 * high * eta**7 * x**7)
    return classical(x, high), quantum(x) + hessian.log() / 2, x**2


def run(high):
    reference = gaussian(Polynomial.constant(1), Polynomial.constant(1), high)
    for mean, width in ((1 + 3 * eta - eta**2 / 5, 1 + eta**2 - eta / 3),
                        (1 + eta / 7 + eta**3, 1 - 4 * eta + 3 * eta**2)):
        assert reference == gaussian(mean, width, high)
    effective, marked = reference
    tree, loop, tagged_tree = stationary(high)
    assert effective.loop(0) == tree
    assert effective.loop(1) == loop
    assert marked.loop(0) == tagged_tree
    assert all(i % 2 == 0 and i >= -2 for n, i, k in effective.keys() | marked.keys())
    return reference


base, mark = run(0)
full, extra = run(1)
assert base.below(6) == full.below(6)  # K=8
assert mark.below(6) == extra.below(6)  # marked K-1=7
leak = (extra - mark).loop(0)
assert leak == -18 * eta**7  # forced discrepancy at marked grade 8
print("All exact chart, tree, one-loop and grading tests passed.")
print("Including the omitted unmarked grade 9 changes the marked tree at grade 8 by -18.")
