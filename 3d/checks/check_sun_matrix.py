"""Finite symbolic checks for the local stress and Fourier argument.

The assertions cover signs, tensor normalizations, moment cancellations,
and the extrapolation algebra. They do not prove the multiscale estimates.
"""
from itertools import combinations, product
import sympy as sp


def vanishes(expr):
    assert sp.cancel(sp.expand(expr)) == 0, expr


def stress_ward():
    a, u, v = sp.symbols('a u v', real=True)
    x, y, z, X, Y, Z = sp.symbols('x y z X Y Z', real=True)
    stress = sp.Matrix([[x, X, Y], [X, y, Z], [Y, Z, z]])
    p = sp.Matrix([a, u, v])
    curl = sp.Matrix([-u, a, 0])
    vanishes(curl.dot(p))
    vanishes((p.T*stress*curl)[0] -
             ((a*a-u*u)*X + a*u*(y-x) - u*v*Y+a*v*Z))
    # Multiply the transverse projection by b squared to avoid division by b.
    b2 = u*u+v*v
    solenoidal = sp.Matrix([-b2, a*u, a*v])
    vanishes(p.dot(solenoidal))
    projected = (a*a-b2)*(u*X+v*Y) - a*(b2*x-u*u*y-v*v*z-2*u*v*Z)
    vanishes((p.T*stress*solenoidal)[0] - projected)
    print("PASS  Three-dimensional shear variation and transverse projection")


def bianchi():
    p = sp.Matrix(sp.symbols("p0:3", real=True))
    a = sp.Matrix(3, 3, sp.symbols("a0:9", real=True))
    w = a*p
    D = p*w.T - w*p.T
    for i, j, l in product(range(3), repeat=3):
        vanishes(p[i]*D[j, l]+p[j]*D[l, i]+p[l]*D[i, j])
    recovered = sp.Matrix([sum(sp.diff(D[l, j], p[l]) for l in range(3))/3
                           for j in range(3)])
    for entry in recovered-(a-sp.eye(3)*sp.trace(a)/3)*p:
        vanishes(entry)
    print("PASS  Quadratic curl and recovery of a traceless multiplier")


def transform():
    A, B, K, E = sp.symbols("A B K E", positive=True)
    terms = [(1, A), (-1, B), (-(B**2-A**2)/(3*K**2), K),
             ((B**2-A**2)/(3*K**2), 2*K)]
    for degree in (0, 2):
        vanishes(sum(coeff*freq**degree for coeff, freq in terms))
    laplace = sum(coeff*E/(E**2+freq**2) for coeff, freq in terms)
    formula = (B**2-A**2)*E*(
        1/((E**2+A**2)*(E**2+B**2)) -
        1/((E**2+K**2)*(E**2+4*K**2)))
    vanishes(laplace - formula)
    d, e = sp.symbols("d e", positive=True)
    assert sp.cancel(laplace.subs({K: A+d+e, B: A+d})).is_positive
    print("PASS  Fourth-order subtraction and positive Laplace kernel")


def matrix():
    d = sp.symbols('d0:3')
    M = sp.Matrix(3, 3, lambda i, j:
                  d[i] if i == j else -(d[i]+d[j])/2)
    W = sp.ones(3, 3) - sp.eye(3)
    h = sp.Matrix(d) + sp.ones(3, 1)*sum(d)
    for i in range(3):
        vanishes((W*M*W.T)[i, i])
        vanishes((W*M)[i, i]+h[i]/2)
        vanishes(d[i]-(h[i]-sum(h)/4))
        j, l = (i+1) % 3, (i+2) % 3
        vanishes((W*M)[l, i]-(h[i]-h[j])/2)
    x, y, z, hi, hj = sp.symbols("x y z hi hj", positive=True)
    dx, dy = x-y-z, y-x-z
    bx, by, dz = dx*hi/x, dy*hj/y, (hi-hj)/z
    vanishes(x*dy*bx-y*dx*by-z*dx*dy*dz)
    beta = -3
    for _ in range(5):
        beta = (sp.Rational(7, 4) + beta)/2
    assert beta > sp.Rational(3, 2)
    print("PASS  Three matrix variances and improvement of exponents")


def extrapolation():
    # Sample the polynomial extrapolation on the plane x=y+z by off-plane
    # cubics. The other variables can have arbitrary data on these grids.
    t0 = (11, 4, 7)
    I = [(11+i for i in range(1, 5)),
         (4-sp.Rational(i, 5) for i in range(1, 5)),
         (7-sp.Rational(i, 5) for i in range(1, 5))]
    I = [tuple(row) for row in I]
    weights = [{v: sp.prod(sp.Rational(t0[idx]-p, v-p)
                           for p in row if p != v) for v in row}
               for idx, row in enumerate(I)]

    def residual(x, y, z):
        dx, dy = x-y-z, y-x-z
        bx = 1/(1+y**5+z**7)
        by = (x+2*z)**9
        dz = 1/(1+x**8+y**4)
        return x*dy*bx-y*dx*by-z*dx*dy*dz

    t0 = tuple(map(sp.Integer, t0))
    ans = sp.Integer(0)
    for size in (1, 2, 3):
        for S in combinations(range(3), size):
            for sample in product(*(I[i] if i in S else (t0[i],)
                                    for i in range(3))):
                assert sample[0] > sample[1]+sample[2]
                coeff = sp.prod(weights[i][sample[i]] for i in S)
                ans += (-1)**(size+1)*coeff*residual(*sample)
    assert ans == residual(*t0)
    assert ans == -2*t0[0]*t0[2]/(1+t0[1]**5+t0[2]**7)
    print("PASS  Cubic elimination with only off-plane samples")


def mixed_flux():
    # Time integrals on the exterior, checked before the common e^{-ER}.
    a, R, E, s, t = sp.symbols('a R E s t', positive=True)
    cosine = (E*sp.cos(s*a*R)-s*a*sp.sin(s*a*R))/(E**2+s**2*a**2)
    sine = (E*sp.sin(s*a*R)+s*a*sp.cos(s*a*R))/(E**2+s**2*a**2)
    vanishes(sp.diff(cosine,R)-E*cosine+sp.cos(s*a*R))
    vanishes(sp.diff(sine,R)-E*sine+sp.sin(s*a*R))
    b = sp.Symbol("b", positive=True)
    for order in range(3):
        vanishes(sp.diff(sp.sin(s*a*t)/a-sp.sin(s*b*t)/b, s, order).subs(s,0))
    # Power accounting for the large-frequency and bounded-stress estimates.
    rho = sp.Rational(1,100)
    assert 2-(1+sp.Rational(1,5))/10 > sp.Rational(7,4)
    assert sp.Rational(1,2)-(3+rho)/16 > sp.Rational(1,4)
    assert sp.Rational(34,16)-1 > sp.Rational(1,4)
    # The two one-variable moments isolate the sum of angular coefficients.
    B, D, ci, cj = sp.symbols("B D ci cj")
    term = (a*a-b*b)*B+a*a*b*b*D-ci*a*a-cj*b*b
    poly = sp.Poly(term, a, b)
    vanishes(poly.coeff_monomial(a*a)+poly.coeff_monomial(b*b)+ci+cj)
    print("PASS  Mixed tails, exponents and torque moment")


if __name__ == '__main__':
    stress_ward()
    bianchi()
    transform()
    matrix()
    extrapolation()
    mixed_flux()
