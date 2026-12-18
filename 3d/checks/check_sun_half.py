"""Integer certificate for the half-unit rotated purity test."""
from functools import lru_cache
from itertools import product
from math import isqrt

S = 10**16
DEN = 2**26
ALO = isqrt(2*DEN**2)
AHI = ALO+1


def ceil(x, y):
    assert y > 0
    return -((-x)//y)


def div(x, y):
    return ceil(x*S, y)


def mul(x, y):
    return ceil(x*y, S)


def sq(x):
    return mul(x, x)


def power(x, high):
    """Directed fixed-point evaluation of x**sqrt(2)."""
    assert x >= 0
    if not x or x == S:
        return x
    n = AHI if (x > S) == high else ALO
    value = x
    bit = DEN
    while bit > 1:
        x = isqrt(x*S)+int(high)
        bit //= 2
        if n & bit:
            value = mul(value, x) if high else value*x//S
    return value


@lru_cache(maxsize=150000)
def up(x):
    return power(x, True)


@lru_cache(maxsize=150000)
def low(x):
    return power(x, False)


def root(x):
    """Lower bound for the 1/sqrt(2) power."""
    return isqrt(low(max(0,x))*S)


def theta(z, y):
    # Upper bound on the folded power sum.
    t = max(ceil(z,2), y)
    return up(t)+up(max(0,z-t))


def coeff(t):
    a0 = ALO*S//DEN
    a1 = ceil(AHI*S, DEN)
    x = 97*S//100
    # Bounds on C, D and lower bounds on the affine minorant.
    c0 = (S+a0)*t*t//(S*up(t))
    c1 = ceil((S+a1)*t*t, S*low(t))
    d0 = a0*t//S
    d1 = mul(a1,t)
    p = 2*x - mul(mul(a1,c1),div(up(x),x)) + d0
    q = -sq(x)+(a0-S)*c0*low(x)//(S*S)
    assert p > 0 and c1 < S
    return c0,c1,d1,p,q,t


tangents = [coeff(t*S//1000) for t in (120,145,90,60)]


def prove(m, out, lo=0, e=0, f=0, w=0, out_e=0, out_f=0, out_w=0):
    """Integers in units of 1/S. lo > 0 invokes the input ratio."""
    e, f, w = e or m, f or m, w or ceil(m,2)
    assert 0 < m <= 268*S//1000 and 0 <= lo <= m
    U = up(S+m)
    V = sq(S+m)
    d0 = max(0,2*(S+lo)**2//(3*S)-S) if lo else 0
    d1 = min(sq(m),max(ceil(sq(m),4),sq(e)+ceil(sq(m-e),4)))
    count = 0

    @lru_cache(maxsize=100000)
    def data(d,h,i,j,k):
        # h is delta. Y,Z bound the first powers.
        G = S+d-i+j+k
        A = 2*up(ceil(i,2))+2*up(ceil(j,2))+4*up(ceil(k,4))
        Y = max(0,ceil(V-S-d+2*i-2*k,4))
        Z = max(0,ceil(V-S-d+2*i+2*k-4*j,4))
        Q = 4*up(ceil(Z,4))
        R = S+h+Q
        F = 2*up(ceil(Y,2))
        C = S+h+2*F+2*Q
        H = up(S+d+2*(j+k))
        return G,A,Y,Z,Q,R,F,C,H

    def visit(dl,dh,il,ih,jl,jh,kl,kh):
        nonlocal count
        count += 1
        if dl > dh:
            return
        l = (m+2*isqrt(5*dl*S-m*m))//5 if 4*dl*S > m*m else 0
        if l > e:
            return
        W = 4*up(ceil(min(w,m-l),4))
        F = 2*up(ceil(min(2*f,m-l),4))
        L = max(low(l),root(dl-sq(f)-ceil(sq(w),4)))
        ih = min(ih,2*up(ceil(max(0,U-S-L),8)))
        jh = min(jh,2*up(ceil(max(0,U+up(S+e)-2*S-2*L+2*F),8)))
        kh = min(kh,4*up(ceil(max(0,U-S-L+W),16)))
        if ih < il or jh < jl or kh < kl:
            return

        H = root(S+dl+2*(jl-ih))
        T = root(S+dl+2*(jl+kl))
        I = 4*root(il//2)
        J = 4*root(jl//2)
        K = 8*root(kl//4)
        z = div(dh,m)
        assert z > 0
        JK = ceil(up(S+ceil(m*up(z),z))-S-dl,2)
        R1 = U-max(H,S+L-W)
        R2 = U-max(H,S+L)+2*F
        R3 = U-T
        if J+K > R1 or I+J > R2 or I+K > R3 or jl+kl > JK:
            return
        jh = min(jh,JK-kl,2*up(ceil(min(R1-K,R2-I),4)))
        kh = min(kh,JK-jl,4*up(ceil(min(R1-J,R3-I),8)))
        ih = min(ih,2*up(ceil(min(R2-J,R3-K),4)))
        if ih < il or jh < jl or kh < kl:
            return

        z = dl*S//m
        hlo = dl*low(z)**2//(z*z) if z else 0
        hhi = up(dh)
        assert 0 <= hlo <= hhi

        def verify(c0,c1,d1,p,q,t,alt,simple):
            for d,h,i,j,k in product((dh,dl),(hlo,hhi),(ih,il),(jh,jl),(kh,kl)):
                G,A,Y,Z,Q,R,F,C,H = data(d,h,i,j,k)
                req = div(H if alt else C, S+(257*S//1000 if simple else out))
                if out_e and not simple:
                    req = max(req,div(R,S+out_e),div(F,out_f),div(Q,out_w))
                lhs = theta(R,req)+sq(Y)+ceil(sq(Z),4)
                loss = mul(d1,G)
                for r,rmax,n in ((i,ih,2),(j,jh,2),(k,kh,4)):
                    if 2*rmax <= n*t:
                        loss += mul(c1,n*up(ceil(r,n))) - r*r//(n*S)
                    else:
                        loss += mul(d1,r)
                b = div(max(0,lhs-c0*(S+h)//S+loss-q),p)
                if theta(G,b)+A >= S+h:
                    return False
            return True

        for simple in ((True,False) if out_e else (False,)):
            for alt in (False,True):
                for args in tangents:
                    if verify(*args,alt,simple):
                        return

        ends = [dl,dh,il,ih,jl,jh,kl,kh]
        widths = [dh-dl,ih-il,jh-jl,kh-kl]
        ix = 2*widths.index(max(widths))
        assert max(widths) > 10**6, ends
        half = sum(ends[ix:ix+2])//2
        lower = ends.copy()
        lower[ix+1] = half
        ends[ix] = half
        visit(*ends)
        visit(*lower)

    visit(d0,d1,0,S,0,S,0,S)
    return count


rows = (
    (26247,26600,25700,0,0,0,15000,5300,2800),
    (26521,26600,26247,0,0,0,15000,5300,2800),
    (26658,26600,26521,0,0,0,15000,5300,2800),
    (26726,26600,26658,0,0,0,15000,5300,2800),
    (26760,26600,26726,0,0,0,15000,5300,2800),
    (26795,26600,26760,0,0,0,15000,5300,2800),
    (26600,26000,0,15000,5300,2800,15000,6200,4000),
    (26000,25700,0,15000,6200,4000),
    (25700,25600),
    (25600,25500),
    (25500,25300),
    (25300,24900),
    (25000,24000),
    (24000,22500),
    (23000,20500),
    (21000,18800),
    (19000,17400),
)

if __name__ == '__main__':
    assert (200000-26795)**2 < 3*100000**2
    assert 1174**2*5 < 7*1000**2
    for row in rows:
        print(row,prove(*(x*S//100000 for x in row)),flush=True)
