"""Finite identities for the phase twist and low-frequency current bounds."""
import sympy as sp


def zero(expr):
    if isinstance(expr, sp.MatrixBase):
        for item in expr:
            zero(item)
        return
    assert sp.simplify(expr) == 0, expr


def twist():
    x, y, t, a, b = sp.symbols("x y t a b", real=True)
    f = sp.exp(-sp.I*t*(y-x))*(a+sp.I*b)
    zero(sp.re(f.diff(t)).subs(t, 0)-(y-x)*b)
    for q in [2, 3, 5]:
        def S(theta):
            return sp.diag(sp.exp(-sp.I*theta),
                           *[sp.exp(sp.I*theta/(q-1))]*(q-1))
        zero(S(t).det()-1)
        zero(sp.exp(sp.I*t)*S(t)[:, 0]-sp.eye(q)[:, 0])
        zero(S(-x)*S(-(y-x))-S(-y))
        h = S(t).diff(t).subs(t, 0)
        zero(sp.trace(h.H*h)/2-sp.Rational(q, 2*(q-1)))
    print("PASS  Last link twist, scalar gradient sign and diagonal metric")


def projected_velocity():
    for q in [2, 3, 4]:
        a = sp.symbols("a", real=True)
        w = sp.Matrix(sp.symbols(f"v0:{q-1}"))
        A = sp.Matrix([[sp.I*a]]).row_join(-w.H).col_join(
            w.row_join(-sp.I*a*sp.eye(q-1)/(q-1)))
        zero(A.H+A)
        zero(A.trace())
        zero(A[:, 0]-sp.Matrix([sp.I*a, *w]))
        phases = [sp.I]*(q-2)+[(-sp.I)**(q-2)]
        V = sp.diag(1, *phases)
        zero(V.det()-1)
        zero((A-V*A*V.H)*V-(A*V-V*A))
    print("PASS  Broken velocity and fixed residual-coordinate tangent")


def transverse_factor():
    z, u, m = sp.symbols("z u m", positive=True)
    G = sp.exp(-m*z)/(4*sp.pi*z)
    second = (u/z)**2*G.diff(z, 2)+(1-(u/z)**2)*G.diff(z)/z
    ratio = m*m+m/z+1/z**2-(u/z)**2*(m*m+3*m/z+3/z**2)
    zero(m*m*G-second-G*ratio)
    # u/z <= 1/3 gives the bound uniformly even at zero mass.
    assert sp.expand(ratio.subs(u,z/3)-sp.Rational(1,2)/z**2).is_positive
    p = sp.symbols("p", real=True)
    zero(sp.diff(-p*p/(p*p+m*m),p,2).subs(p,0)/2+1/m**2)
    print("PASS  Transverse radial lower bound and inverse-mass moment")


if __name__ == "__main__":
    twist()
    projected_velocity()
    transverse_factor()
