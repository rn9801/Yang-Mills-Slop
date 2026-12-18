"""Outward-rounded integer computation for the rotated purity criterion."""
from functools import lru_cache
from fractions import Fraction
from math import isqrt

S = 10**14


def ratio(a,b):
    assert b > 0
    return -((-a)//b)


def mul(a,b):
    return ratio(a*b,S)


def sq(x):
    return mul(x,x)


def rt(x):
    assert x >= 0
    return isqrt(x*S)+1


def power(x, upper):
    """Bound x**sqrt(2) using 181/128 < sqrt(2) < 1449/1024."""
    assert x >= 0
    if not x:
        return 0
    if (x > S) == upper:
        n, den = 1449, 1024
    else:
        n, den = 181, 128
    out = x
    n -= den
    while den > 1:
        x = rt(x) if upper else isqrt(x*S)
        den //= 2
        if n & den:
            out = mul(out,x) if upper else out*x//S
    return out


@lru_cache(maxsize=100000)
def up(x):
    return power(x,True)


@lru_cache(maxsize=100000)
def down(x):
    return power(x,False)


def prove(m,e,b,m1,e1):
    # Table entries here are fixed-point quantities in units 1/S.
    # b is the lower bound b_* minus 1.
    assert 0 < e <= m and m%4==e%4==0
    U, H, V = up(S+m),up(S+e),sq(S+m)
    assert U*U < 2*S*S
    d0 = S + max(sq(up(e))+4*sq(up((m-e)//4)),4*sq(up(m//4)))
    count = 0

    def subcheck(g,Q, j0,j1,d0,d1,depth):
        nonlocal count
        corners = []
        for j in (j0,j1):
            for d in (d0,d1):
                x = ratio(V+3*j+d,4)
                y = max(0,ratio(V-j+d,4))
                w = max(0,ratio(V-j-3*d,4))
                G = g - sq(y) - ratio(sq(w),4)
                if G <= 0:
                    return False
                xc = max(x,rt(G))
                if xc*V > 2*g*S or xc*xc >= 2*G*S:
                    return False
                c = (xc+isqrt(2*G*S-xc*xc))//2
                corners.append((x,y,w,c))
        c = min(C for _,_,_,C in corners)
        Cp = down(c)
        # Take each corner maximum before minimizing between bounds.
        ms,es = [0,0],[0,0]
        for x,y,w,_ in corners:
            w2 = 4*up(ratio(w,4))
            y2 = 4*up(ratio(y,2))
            p = up(max(0,x-c))
            for i,q in enumerate((p,Q-Cp+w2)):
                ms[i] = max(ms[i],q+y2+w2)
                es[i] = max(es[i],q)
        if min(es)*S < e1*Cp and min(ms)*S < m1*Cp:
            count += 1
            return True
        if depth <= 0:
            return False
        depth -= 1
        if j1-j0 >= d1-d0:
            mid = (j0+j1)//2
            return subcheck(g,Q,j0,mid,d0,d1,depth) and subcheck(g,Q,mid,j1,d0,d1,depth)
        mid = (d0+d1)//2
        return subcheck(g,Q,j0,j1,d0,mid,depth) and subcheck(g,Q,j0,j1,mid,d1,depth)

    def check(lo,hi,u,v):
        # lo,hi bound xi. u,v bound the first even sum u.
        k = ratio(v+S+hi,2)
        z = ratio(v-S-lo,2)
        o = min(U-u, v-S)
        assert k<=U and o>=0
        if z < 0 or k*U < S*S:
            return True
        spare = m - isqrt(down(max(0,lo))*S)
        if spare < 0:
            return True
        B = 4*up(ratio(spare,4))
        Q = min(d0,S+sq(max(0,hi)+ratio(B,2))+ratio(sq(B),4))
        f = max(0,lo)
        a = f*S//e
        d = S + f*a*a*down(a)//S**3
        d = max(d,S+b)
        D = d - ratio(sq(z)+sq(o),2)
        if D*S > k*k or d > Q:
            return True
        if 2*D*S <= k*k:
            return False
        r = (k+isqrt(2*D*S-k*k))//2
        assert 2*r >= k
        ell = (down(r)**2+down(k-r)**2)//S
        t = min(k,ratio(k+isqrt(2*min(Q*S,k*k)-k*k)+1,2))
        j1 = up(t)+up(k-t)
        j0 = down(r)-2*up(ratio(o,2))
        if j1 < j0:
            return True
        dlo,dhi = -4*up(ratio(o,4)),2*up(ratio(z,2))
        return subcheck(ell,Q,j0,j1,dlo,dhi,max(0,min(10,42-max(hi-lo,v-u).bit_length())))

    boxes = [(-2*up(m//4),up(e),S,ratio(U+H,2))]
    done = 0
    while boxes:
        lo,hi,u,v = boxes.pop()
        if check(lo,hi,u,v):
            done += 1
            continue
        if max(hi-lo,v-u)<10**7:
            print('Failed',m,e,hi,v)
            raise AssertionError()
        if hi-lo >= v-u:
            mid = (lo+hi)//2
            boxes.extend([(lo,mid,u,v),(mid,hi,u,v)])
        else:
            mid = (u+v)//2
            boxes.extend([(lo,hi,u,mid),(lo,hi,mid,v)])
    return done,count


rows = (
    (2070,2070,0,2160,1370),
    (2090,2090,100,2160,1370),
    (2160,1370,0,2100,1150),
    (2100,1150,0,1930,1050),
    (1930,1050,0,1710,1000),
)
if __name__ == '__main__':
    assert 181**2 < 2*128**2 and 1449**2 > 2*1024**2
    delta = Fraction(1207,1000)**2*5/7-1
    assert delta**11 > Fraction(1,100)**6*Fraction(209,1000)**5
    assert 2*Fraction(209,1000)/(1+Fraction(209,1000)**2) > Fraction(2,5)
    assert Fraction(1171,1000)**2 < Fraction(11,8)
    for row in rows:
        print(row,prove(*(x*S//10000 for x in row)),flush=True)
