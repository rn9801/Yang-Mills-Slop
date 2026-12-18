"""Diagnostic tests for the projected lattices and primitive-vector unfolding."""
from math import gcd, hypot, sqrt, exp, pi
import numpy as np


def shortest_planar(j, u, l):
    best = None
    for b in range(1, int(3*sqrt(l/j)) + 4):
        n = round(-b*u/l)
        value = hypot(b*j, b*u+n*l)
        if best is None or value < best[0]:
            best = value, b, n
    return best


def test_projection():
    rng = np.random.default_rng(831)
    l, D = 100000., 3.
    for _ in range(1000):
        h0 = int(rng.integers(1, 11))
        y = ((rng.integers(0, h0, size=2) / h0) * l +
             rng.uniform(-2, 2, size=2))
        j = rng.uniform(2., 4.)
        r,b,n = shortest_planar(j, y[0], l)
        z,e,o = shortest_planar(r, b*y[1], l)
        h, a1, a2 = e*b,e*n,o
        assert gcd(h, a1, a2) == 1
        assert abs(z-hypot(h*j,h*y[0]+a1*l,h*y[1]+a2*l)) < 1e-8
        short = []
        for k in range(1, int(30*D/j)+1):
            a = np.round(-k*y/l).astype(int)
            val = hypot(k*j, *(k*y+a*l))
            if gcd(k, *a)==1 and val < 30*D:
                short.append((k, *a))
        assert short == ([(h,a1,a2)] if z < 30*D else [])
    print("PASS  two successive shortest-vector projections against direct enumeration")


def test_unfolding():
    n, l, j, E = 280, 14., 1.7, 1.
    y = l*(np.arange(n)/n-.5)
    I = y[:,None]
    J = y[None,:]
    lhs,rhs = 0.,0.
    for h in range(1,6):
        count = sum(gcd(h,a,b)==1 for a in range(h) for b in range(h))
        rhs += (2*pi*j*j/l**2)*count/h*exp(-h*j*E)/(h*j*E)
        for a in range(-h//2-3,h//2+4):
            for b in range(-h//2-3,h//2+4):
                if gcd(h,a,b)>1:
                    continue
                z = np.sqrt((h*j)**2+(h*I+l*a)**2+(h*J+l*b)**2)
                lhs += np.mean((j/z)*np.exp(-E*z))
    assert abs(lhs-rhs)<1e-12
    print("PASS  primitive vector unfolding, direct and radial", lhs, rhs)


def test_shifted_boson():
    """A free relativistic boson provides an exact independent solvable comparison."""
    l, mass, j = 36., 1.8, 3.
    p = 2*pi*np.arange(-90,91)/l
    energies = np.sqrt(mass*mass+p[:,None]**2+p[None,:]**2)
    shifts = [(0., 0.), (2., -3.), (l/2,0.), (l/3, 2*l/3), (l/2, l/3)]
    for u,d in shifts:
        direct = -np.sum(np.log1p(-np.exp(-j*energies+1j*(u*p[:,None]+d*p[None,:])))).real
        primitive = 0.
        for h in range(1,10):
            for a in range(-h-1,h+2):
                for b in range(-h-1,h+2):
                    if gcd(h,a,b)>1:
                        continue
                    z = hypot(h*j, h*u+l*a, h*d+l*b)
                    trace = -np.sum(np.log1p(-np.exp(-z*energies)))
                    primitive += (j/z)*trace
        assert abs(direct-primitive)<1.e-12, (direct,primitive)
    print("PASS  exact free boson shifted sums and primitive-vector reduction")


def test_integer_inversion():
    from scipy.integrate import quad
    from scipy.stats import binom
    # A Bernstein polynomial in exp(-E), derivative evaluated by forward differences.
    N=310
    atoms = [(1.1, 3), (1.6, 2)]
    grid = -np.log(np.arange(1,N+1)/N)
    samples = np.concatenate(([0.],np.maximum(0.,1.-((grid-1.45)/.64)**2)**4))
    diff = N*np.diff(samples)
    def derivative(E):
        x = exp(-E)
        return -x*np.dot(diff,binom.pmf(np.arange(N), N-1, x))
    expected = sum(a*np.dot(samples,binom.pmf(np.arange(N+1),N,exp(-mass)))
                   for mass,a in atoms)
    recovered = sum(-a*quad(derivative,mass,6.,epsabs=2.e-12)[0] for mass,a in atoms)
    assert abs(recovered-expected)<1.e-11, (recovered,expected)
    print("PASS  Bernstein inversion with integer multiplicities, test error", abs(recovered-expected))


if __name__ == '__main__':
    test_projection()
    test_unfolding()
    test_shifted_boson()
    test_integer_inversion()
