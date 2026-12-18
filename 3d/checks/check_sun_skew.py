"""Certified bounds for the eight half-period transfer steps.

Only Python integer operations enter the checks. Endpoints are multiples of
10**-26. Products, quotients and square roots round outwards. The logarithm
and exponential enclosures use absolutely convergent series with explicit
remainders. No partition function of an interacting model is evaluated.
"""

from math import isqrt


SCALE = 10**26


def ceil_ratio(num, den):
    return -((-num) // den)


class Interval:
    def __init__(self, low, high):
        assert low <= high
        self.lo, self.hi = low, high

    def __lt__(self, other):
        return self.hi < exact(other).lo

    def __gt__(self, other):
        return exact(other) < self

    def __add__(self, other):
        other = exact(other)
        return Interval(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-exact(other))

    def __rsub__(self, other):
        return exact(other) - self

    def __mul__(self, other):
        other = exact(other)
        products = [x*y for x in (self.lo, self.hi) for y in (other.lo, other.hi)]
        return Interval(min(products) // SCALE, ceil_ratio(max(products), SCALE))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = exact(other)
        assert other.lo > 0
        return self * Interval(SCALE**2 // other.hi, ceil_ratio(SCALE**2, other.lo))

    def __rtruediv__(self, other):
        return exact(other) / self

    def __pow__(self, exponent):
        if type(exponent) is int and exponent >= 0:
            result = exact(1)
            for _ in range(exponent):
                result *= self
            return result
        return exp(log(self) * exponent)

    def __rpow__(self, base):
        return exact(base) ** self


def exact(value):
    if isinstance(value, Interval):
        return value
    assert type(value) is int
    return Interval(value * SCALE, value * SCALE)


def sqrt(x):
    x = exact(x)
    assert x.lo > 0
    return Interval(isqrt(x.lo * SCALE), isqrt(x.hi * SCALE) + 1)


def near_log(x):
    # 0 <= v <= 1/3. The omitted tail is at most
    # 2*(1/3)**81 / (81*(1-1/9)) < 10**-26.
    assert SCALE <= x.lo <= x.hi <= 2*SCALE
    v = (x-1)/(x+1)
    t = v
    acc = exact(0)
    for i in range(40):
        acc += t / (2*i+1)
        t *= v*v
    return 2*acc + Interval(0, 1)


LOG_TWO = near_log(exact(2))


def log(x):
    assert x.lo > 0
    n = 0
    while x.lo < SCALE:
        x *= 2
        n -= 1
    while x.hi > 2*SCALE:
        x /= 2
        n += 1
    return near_log(x) + n*LOG_TWO


def exp(x):
    # The order-32 Taylor error for |x| <= 1 is <= 3/33! < 10**-26.
    n = 0
    while max(abs(x.lo), abs(x.hi)) > SCALE:
        x /= 2
        n += 1
    result = exact(1)
    for i in range(32, 0, -1):
        result = 1 + x*result/i
    result += Interval(-1, 1)
    for _ in range(n):
        result *= result
    return result


# Columns are m in thousandths, r and z in millionths, then m' in thousandths.
ROWS = (
    (172, 980605, 951259, 170),
    (170, 981159, 952779, 166),
    (166, 982234, 955705, 158),
    (158, 984256, 961132, 143),
    (143, 987617, 969940, 117),
    (117, 992111, 981466, 81),
    (81, 996389, 991900, 43),
    (43, 999027, 997907, 16),
)


def check_step(row):
    m, r, z, out = [exact(n)/d for n, d in zip(row, (1000, 10**6, 10**6, 1000))]
    a = sqrt(2) + Interval(-SCALE//10**9, SCALE//10**9)
    u, v = (1+m)**a, (1+m)**(a*a)
    c = 1 + m**(2*a)
    k = (u+1+m**a)/2
    assert 1 < k < u and 1 < c < k*k < 2*c
    assert u*u < 2 and c/u < r < 1
    assert r*r+(u-r)**2/2 < 1
    assert r*r+(k-r)**2+(u-k)**2/2 < 1
    b = r**a + (u-r)**(2-a) * (c-r*r)**(a-1)
    ell = r**(2*a) + (1-r*r)**(2*a-1)/(u-r)**(2*a-2)
    t = (k+sqrt(2*c-k*k))/2
    assert c/k < t < k
    j = t**a + (k-t)**a
    lo = 2*r**a - b
    assert lo < 2*j-b < b < v
    if row[0] == 172:
        assert 9536 < 10**4*ell < 9538
        assert 11018 < 10**4*b < 11020
        assert 10704 < 10**4*j < 10705
    assert (v+3*b)/8 < ell/v < z
    corners = ((lo, lo), (lo, b), (b, lo), (b, 2*j-b), (2*j-b, b))
    bounds = []
    for p, q in corners:
        x, y, w = (v+2*p+q)/4-z, (v-q)/4, (v-2*p+q)/4
        # At all tabulated corners the positive parts are unnecessary.
        assert x > 0 and y > 0 and w > 0
        assert z*z + x*x + y*y + w*w/4 < ell
        new = (x**a + 4*(y/2)**a + 4*(w/4)**a) / z**a
        assert new < out
        bounds.append(ceil_ratio(new.hi*10**6, SCALE))
    return max(bounds)


def main():
    assert 2*172*1000*3 > 1000**2+172**2
    assert (1000+16)**2 < 1033*1000
    assert all(first[3] == second[0] for first, second in zip(ROWS, ROWS[1:]))
    limits = [check_step(row) for row in ROWS]
    assert limits == [169907, 165673, 157478, 142097, 116450, 80238, 42795, 15700]
    print("Half-period transfer bounds in millionths", limits)


if __name__ == "__main__":
    main()
