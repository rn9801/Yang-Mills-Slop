"""Exact rational certificate for the two-parity transfer test.

Uses outward rounding only at square, fourth and cube roots.
No interacting partition function is evaluated.
"""
from fractions import Fraction as F
from math import isqrt

S = 10**14
UNIT = F(1, S)


def iroot(n, d):
    """Largest integer r >= 0 with r**d <= n."""
    assert n >= 0
    if n == 0:
        return 0
    if d == 2:
        r = isqrt(n)
    elif d == 4:
        r = isqrt(isqrt(n))
    else:
        assert d == 3
        r = 1 << ((n.bit_length() + 2) // 3)
        while True:
            t = (2*r + n // (r*r)) // 3
            if t >= r:
                break
            r = t
    assert r**d <= n < (r+1)**d
    return r


def root(x, d=2):
    return F(iroot((x*S**d)//1, d), S)


def up(x):
    return root(x**4, 3) + UNIT


def down(x):
    return root(x**4, 3)


def pos(x):
    return max(F(0), x)


def prove(m, e, base, m1, e1):
    U = up(1+m)
    V = up(U)
    H = up(1+e)
    assert U**2 < 2
    d0 = 1 + max(up(e)**2+4*up((m-e)/4)**2, 4*up(m/4)**2)

    def check(lo, hi, low, high):
        # first interval for xi, second for u
        K = (high+1+hi)/2
        assert K <= U
        Z = (high-1-lo)/2
        O = U-low
        if Z < 0 or K < 1/U:
            return True
        spare = m-root(pos(lo)**3, 4)
        if spare < 0:
            return True
        R = 4*up(spare/4)
        dplus = min(d0, 1+(pos(hi)+R/2)**2+R**2/4)
        dminus = max(base, 1+pos(lo)**5/e**4)
        D = dminus - (Z**2+O**2)/2
        if D > K*K or dminus > dplus:
            return True
        if 2*D <= K*K:
            return False
        r = (K + root(2*D-K*K))/2
        ell = down(r)**2+down(K-r)**2
        t = min(K, (K+root(2*min(dplus, K*K)-K*K)+UNIT)/2)
        J = up(t)+up(K-t)
        j0 = down(r)-2*up(O/2)
        dlo, dhi = -4*up(O/4), 2*up(Z/2)
        if j0 > J:
            return True
        corners = []
        for j in (j0, J):
            for d in (dlo, dhi):
                X = (V + 3*j + d)/4
                Y = pos((V-j+d)/4)
                W = pos((V-j-3*d)/4)
                G = ell - Y**2-W**2/4
                if G <= 0:
                    return False
                Xcap = max(X, root(G)+UNIT)
                if Xcap*V > 2*ell or Xcap**2 >= 2*G:
                    return False
                z = (Xcap+root(2*G-Xcap**2))/2
                corners.append((X, Y, W, z))
        z = min(row[3] for row in corners)
        for X, Y, W, _ in corners:
            E = up(pos(X-z))
            if E >= e1*down(z) or E+4*up(Y/2)+4*up(W/4) >= m1*down(z):
                return False
        return True

    boxes = [(-2*up(m/4),up(e),1/U,(U+H)/2)]
    n = 0
    while boxes:
        lo, hi, low, high = boxes.pop()
        if check(lo,hi,low,high):
            n += 1
            continue
        if max(hi-lo, high-low) <= F(1, 10**7):
            print('Failed', float(m), float(e), float(hi), float(high))
            raise AssertionError('raise the ceiling or refine the subdivision')
        if hi-lo >= high-low:
            mid = (lo+hi)/2
            boxes.extend([(lo,mid,low,high),(mid,hi,low,high)])
        else:
            mid = (low+high)/2
            boxes.extend([(lo,hi,low,mid),(lo,hi,mid,high)])
    return n


# m, e, lower bound for B_2, new m, new e in units 10^-5
ROWS = (
    (19200, 19200, 100000, 20470, 13980),
    (19461, 19461, 101010, 20470, 13980),
    (20470, 13980, 100000, 20550, 12600),
    (20550, 12600, 100000, 20300, 12100),
    (20300, 12100, 100000, 19750, 11650),
    (19750, 11650, 100000, 18850, 11050),
    (18850, 11050, 100000, 17400, 10100),
    (17400, 10100, 100000, 15200, 8800),
    (15200, 8800, 100000, 13000, 8000),
    (13000, 8000, 100000, 9600, 5200),
    (9600, 5200, 100000, 6100, 3200),
    (6100, 3200, 100000, 3150, 1500),
    (3150, 1500, 100000, 1350, 690),
)


def main():
    m = F(19461,100000)
    assert 2*m/(1+m*m) > F(3,8)
    assert ((1+F(192,1000))**2*8/11-1)**5 > F(101,10000)**3*m**2
    a = 32*F(3,4)**12
    assert 4*a*a-2*a < F(21,10)
    assert (1+F(1350,10**5))**21 < F(1029,1000)**10
    assert ROWS[0][3:] == ROWS[1][3:]
    assert all(r[3:] == t[:2] for r,t in zip(ROWS[1:], ROWS[2:]))
    counts = []
    for row in ROWS:
        n = prove(*(F(k,10**5) for k in row))
        print(row, n, flush=True)
        counts.append(n)
    assert counts == [30, 25, 51, 46, 49, 32, 26, 21, 6, 13, 8, 5, 2]


if __name__ == "__main__":
    main()
