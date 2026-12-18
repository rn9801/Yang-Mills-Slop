"""Enclose the constants in the differential test using rational arithmetic.

The inequalities checked below are sufficient conditions on an unknown
Yang-Mills ratio. This file does not assert that the conditions hold.
"""
from fractions import Fraction as F
from math import factorial


class Interval:
    """Closed rational interval. Comparisons require separated bounds."""

    def __init__(self, lo, hi=None):
        self.lo = F(lo)
        self.hi = self.lo if hi is None else F(hi)
        assert self.lo <= self.hi

    @staticmethod
    def of(a):
        return a if isinstance(a, Interval) else Interval(a)

    def __lt__(self, other):
        return self.hi < self.of(other).lo

    def __gt__(self, other):
        return self.lo > self.of(other).hi

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __add__(self, other):
        b = self.of(other)
        return Interval(self.lo+b.lo, self.hi+b.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-self.of(other))

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        b = self.of(other)
        bounds = (self.lo*b.lo, self.lo*b.hi, self.hi*b.lo, self.hi*b.hi)
        return Interval(min(bounds), max(bounds))

    __rmul__ = __mul__

    def reciprocal(self):
        assert self.lo*self.hi > 0
        return Interval(1/self.hi, 1/self.lo)

    def __truediv__(self, other):
        return self * self.of(other).reciprocal()

    def __rtruediv__(self, other):
        return other * self.reciprocal()

    def __pow__(self, exponent):
        exponent = self.of(exponent)
        assert self.lo > 0 and exponent.lo == exponent.hi
        p, q = exponent.lo.numerator, exponent.lo.denominator
        if p < 0:
            return (self ** (-exponent.lo)).reciprocal()
        if q == 1:
            return Interval(self.lo**p, self.hi**p)

        def bracket(t):
            target = t**p
            lo, hi = F(0), F(1)
            while hi**q < target:
                hi *= 2
            while hi-lo > F(1, 10**16):
                mid = (lo+hi)/2
                if mid**q < target:
                    lo = mid
                else:
                    hi = mid
            assert lo**q <= target <= hi**q
            return lo, hi

        return Interval(bracket(self.lo)[0], bracket(self.hi)[1])


def ln(x):
    def series(t):
        assert 1 <= t <= 2
        u = (t-1)/(t+1)
        k = 30
        center = 2*sum(u**(2*j+1)/(2*j+1) for j in range(k))
        tail = 2*u**(2*k+1)/((2*k+1)*(1-u*u))
        return Interval(center, center+tail)

    def bracket(t):
        assert t > 0
        k = 0
        while t < 1:
            t *= 2
            k -= 1
        while t > 2:
            t /= 2
            k += 1
        return series(t) + k*series(F(2))

    x = Interval.of(x)
    return Interval(bracket(x.lo).lo, bracket(x.hi).hi)


def exp(x):
    x = Interval.of(x)
    assert 0 <= x.lo <= x.hi <= 1

    def partial(t):
        return sum(t**k/factorial(k) for k in range(19))

    return Interval(partial(x.lo), partial(x.hi)+F(3, factorial(19)))


def verify():
    r = Interval
    p = r(11)/6
    a = r(3)/4
    z = r('.143')
    b = z/(1+(1-z**2)**F(1, 2))
    m = r('.05732')
    lower, upper = r('.056182'), r('.056184')
    d_min, d1_max = r('.095123'), r('.09691')

    def f(t):
        return p*ln(1+t)-ln(1+t**p)

    def B(t):
        return 1/(1+t)-3*t**(p-1)/(1+t**p)

    def G(t):
        return p*(2*ln(1+t)-t*ln(1/t)*B(t))

    def threshold(t):
        return 2*t**(p/2)/(1+t**p)

    assert G(lower) < 0 < G(upper)
    assert r('.14210') < threshold(lower) < threshold(upper) < r('.14212')
    assert f(b**(2/p)) < r('.095735')
    assert f(lower) > d_min
    assert r('.09690') < f(m) < d1_max
    slope = (2/(1+lower) - (ln(1/m)-1)*B(m)
             + m*ln(1/m)*((1+lower)**(-2)+3*(p-1)*lower**(p-2)))
    slope /= (1+m)**(-1)-m**(p-1)
    assert slope < r('1.72')
    assert d_min+p**r('1.72')*(r('.095735')-d_min) < r('.09690')
    t = r('.05325')
    assert exp(d_min/p)-1 > t
    assert (ln(1+t**a)-a*ln(1+t))/p > r('.0361')
    U = ln(1+m**p)+p*m**p*ln(1/m)
    assert d1_max-p**(-3)*d_min+(1-p**(-3))*U < r('.1092')
    delta = r('.000084')
    theta = (a-1/p)/(p-1/p)
    assert theta.lo == theta.hi == F(27, 170)
    assert delta**theta*(exp(r('.1092'))-1+delta)**(1-theta) < r('.03666')
    assert exp(r('.0361'))-1 > r('.03675')
    assert 2*p*(-delta*ln(delta)-(1-delta)*ln(1-delta)) > r('.00319')
    assert r('1.72')*(d1_max-d_min)-r('.00319') < r('-.0001')
    print("All rational enclosures for the sufficient threshold 0.143 passed.")


if __name__ == "__main__":
    verify()
