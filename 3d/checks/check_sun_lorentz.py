"""Symbolic normalizations in the invariant scalar and current pair formulas.

These calculations verify the algebraic and radial factors. The continuous
spectral representation and its estimates use the analytic arguments in the
manuscript.
"""
import sympy as sp


def zero(expr):
    if isinstance(expr, sp.MatrixBase):
        for item in expr:
            zero(item)
        return
    result = sp.simplify(expr)
    assert result == 0, result


def shell_matrix():
    E, p1, p2, t, x = sp.symbols("E p_1 p_2 t x", real=True)
    P = sp.Matrix([E, p1, p2])
    H = sp.diag(1, -1, -1)
    W = sp.diag(sp.I, 1, 1)
    mass_squared = (P.T*H*P)[0]
    density = P*P.T - mass_squared*H
    zero(P.T*H*density)
    deriv = sp.Matrix([-E, sp.I*p1, sp.I*p2])
    zero(W*density*W - (mass_squared*sp.eye(3)-deriv*deriv.T))
    zero((W*density*W).trace() - 2*mass_squared)

    A = sp.Matrix([[0, -1, 0], [1, 0, 0], [0, 0, 0]])
    B = sp.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 0]])
    zero(W.H*A*W-sp.I*B)
    zero(p1*density.diff(E)+E*density.diff(p1)-B*density-density*B.T)
    kernel = sp.exp(-E*t+sp.I*p1*x)
    zero(t*kernel.diff(x)-x*kernel.diff(t) +
         sp.I*(p1*kernel.diff(E)+E*kernel.diff(p1)))
    print("PASS  Time reflection sign and conserved boost-covariant shell")


def null_shear():
    H = sp.diag(1, -1, -1)
    P = sp.Matrix([1, 1, 0])
    N = sp.Matrix([1, -1, 0])/2
    e = sp.Matrix([0, 0, 1])
    b = sp.symbols("b", real=True)
    L = (sp.Matrix.hstack(P, e+b*P, N+b*e+b**2*P/2) *
         sp.Matrix.hstack(P, e, N).inv())
    zero(L.T*H*L-H)
    zero(L*P-P)
    zero(L*P*P.T*L.T-P*P.T)
    print("PASS  Null stabilizer preserves the metric and the derivative shell")


def short_distance():
    u, m, q = sp.symbols("u m q", positive=True)
    Y = sp.exp(-m*u)/(4*sp.pi*u)
    zero(Y.diff(u, 2) + 2*Y.diff(u)/u - m**2*Y)
    G = Y.subs(m, 0)
    scalar = 4*q*G**2
    current_trace = 2*q*G.diff(u)**2
    c_o = q/sp.pi
    c_j = q/(8*sp.pi)
    zero(sp.integrate(c_o*Y, (m, 0, sp.oo)) - scalar)
    zero(sp.integrate(2*m**2*c_j*Y, (m, 0, sp.oo)) - current_trace)
    p = sp.symbols("p", positive=True)
    gr = sp.integrate(1/(p**2+m**2), (m, 0, sp.oo))
    zero(p*c_o*gr - q/2)
    zero(p*c_j*gr - q/16)
    print("PASS  Scalar and current spectral slopes and Fourier normalizations")


def response():
    z, m, g, r = sp.symbols("z m g r", positive=True)
    p = sp.Matrix(sp.symbols("p0:3", real=True))
    curl2 = p.dot(p)*sp.eye(3)-p*p.T
    response = sp.eye(3)-curl2/(p.dot(p)+m**2)
    zero(response*(sp.eye(3)+curl2/m**2)-sp.eye(3))
    zero(response*p-p)
    zero((g*r**sp.Rational(3, 2))**2 * r**(-6) * r - g**2/r**2)
    zero((g*r**sp.Rational(1, 2))**2 * r**(-6) * r**3 - g**2/r**2)
    # The subtracted transform differs from the direct transform by one
    # identity contact for each unit of spectral weight at positive mass.
    zero((m**2*sp.eye(3)+p*p.T)/(p.dot(p)+m**2)-sp.eye(3)
         + curl2/(p.dot(p)+m**2))
    print("PASS  Massive response, scaling exponents and the current contact")


if __name__ == "__main__":
    shell_matrix()
    null_shear()
    short_distance()
    response()
