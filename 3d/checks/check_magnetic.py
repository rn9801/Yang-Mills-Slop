"""Independent finite-plaquette and lattice-resolvent diagnostics for the scalar source."""
import numpy as np
from scipy.integrate import quad
from scipy.special import ive
from math import pi, exp

E = np.eye(3, dtype=int)
I = np.eye(3, dtype=complex)
H = 1j * np.diag([0, 1, -1])


def charged(w, color=1):
    X = np.zeros((3, 3), dtype=complex)
    X[color, 0], X[0, color] = w, -np.conj(w)
    return X


def dot(X, Y):
    return np.vdot(X, Y).real/2


def potential(x, i):
    return (x[0]*(i == 1) - x[1]*(i == 0))*H/2


def product(left, right):
    """Nilpotent marks for background f=1, row argument a=2 and column argument b=4."""
    out = {}
    for n, A in left.items():
        for m, B in right.items():
            if (n & m) == 0:
                out[n | m] = out.get(n | m, 0.) + A @ B
    return out


def spin_entry(i, j, X, Y):
    # First link displacement X on (0,i), second displacement Y on every j-link.
    def link(x, k, sign):
        A = sign * X if i == k and np.all(x == 0) else 0*X
        B = sign * Y if j == k else 0*Y
        G = {0:I, 1:sign*potential(x, k)}
        U = {0:I, 2:A, 4:B, 6:(A@B + B@A)/2}
        return product(U, G) if sign == 1 else product(G, U)

    wilson = 0.
    for k in range(3):
        if k == i:
            continue
        for x in (0*E[0], -E[k]):
            P = product(link(x, i, 1), link(x+E[i], k, 1))
            P = product(P, link(x+E[k], i, -1))
            P = product(P, link(x, k, -1))
            wilson -= np.trace(P[7]).real/2

    gaugefix = 0.
    for x, val in ((0*E[0], -X), (E[i], X)):
        P = potential(x-E[j], j)
        gaugefix += dot(val, -P@Y + Y@P)
    return wilson, gaugefix


def spin_check():
    for color in [1, 2]:
        u, v = charged(1., color), charged(1j, color)
        assert dot(u,u) == dot(v,v) == 1
        # Test using i times the complex input Y so -2i*mu appears with real sign +2*mu.
        for i in range(3):
            for j in range(3):
                S = H * ((i == 0 and j == 1) - (i == 1 and j == 0))
                for X in [u, v]:
                    for Y in [u, v]:
                        W, G = spin_entry(i,j,X,Y)
                        expected = -2 * dot(X, S @ Y - Y @ S)
                        assert abs(W+G - expected)<1e-14, (i,j,X,Y,W,G,expected)
        print("PASS  charged color", color, "spin entry W, gauge and sum",
              *spin_entry(0,1,u,v), sum(spin_entry(0,1,u,v)))
    # Fundamental direction map on the charged real space is isometric.
    for i in [1, 2]:
        for z in [1, 1j, 2 - 3j]:
            X=charged(z, i)
            assert dot(X,X)==np.vdot(X[:,0], X[:,0]).real


def I_mass(r, order):
    # r^3 int (cos p1 cos p2)^order / (r^2 + Delta)^3 d^3p/(2pi)^3.
    def integrand(z):
        t = (z/r)**2
        return (z**5 * exp(-z*z) * ive(0, 2*t) * ive(order, 2*t)**2/r**3)
    value, err = quad(integrand, 0., 10., epsabs=1e-13, epsrel=1e-12, points=[r, 5*r])
    assert err < 1e-11
    return value


def determinant_check():
    target = -11/(24*pi)
    for r in [.25, .10, .025, .01, .0025]:
        A, B = I_mass(r, 0), I_mass(r, 1)
        calc = -16*A + (4/3)*B
        print(f"r={r:.4g}   Wilson model derivative {calc:.11f}   "
              f"relative error {calc/target-1:.3g}   universal {target:.11f}")
    assert abs(calc/target-1) < 1e-5
    assert abs(A - 1/(32*pi))<2e-7
    # Landau heat trace and sign, independent quadrature in proper time.
    heat = -2*(11/3)/(4*pi)**1.5 * quad(lambda t: t**.5 * exp(-t), 0, np.inf)[0]
    assert abs(heat-target)<1e-11
    print("PASS  one charged massive vector, ghost, Goldstone and scalar-source normalization",
          heat, heat/2, -11/(48*pi))


if __name__ == '__main__':
    spin_check()
    determinant_check()
