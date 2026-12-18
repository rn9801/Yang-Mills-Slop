"""Finite diagnostics for sun_shrink.tex, requiring NumPy and SciPy."""
from math import pi, sqrt

import numpy as np
from numpy.testing import assert_allclose
from scipy.integrate import quad


def grid(M, phase):
    # Dispersion at M-by-M twisted spatial momentum.
    ks = np.arange(-M//2, M//2)
    shifts = [np.sin((2*pi*ks+z)/(2*M)) for z in phase]
    return 2*np.arcsinh(np.hypot(shifts[0][:, None],shifts[1][None,:]))


def diff(M, phase):
    return M*np.sum(grid(M,phase)-grid(M,(0.,0.)))


def direct_change(phi, shift):
    def term(y,p):
        a = np.hypot(y,p)
        return np.log1p((np.sin(phi/2)/np.sinh(a/2))**2)/pi
    return sum(quad(lambda p:term(2*pi*j+shift,p),0,72,
                    epsabs=1e-10)[0] for j in range(-10,11))


def test_phase():
    for x,y in ((.05,.03),(.45,-.8),(1.25,2.8),(np.pi,np.pi)):
        ref = direct_change(x,y)+direct_change(y,0.)
        a,b,c = [diff(M,(x,y)) for M in (32,64,128)]
        assert min(a,b,c)>0.
        assert abs(c-ref) < .001
        assert abs((4*c-b)/3-ref) < 2e-6
        print(f"PASS  phase {(x,y)} spatial differences {a:.7f}, {b:.7f}, "
              f"{c:.7f}, continuous {ref:.7f}")

    v = np.array([3.,4.])/5
    for eps in (1e-2,1e-3,1e-4):
        slope = diff(64,eps*v)/eps
        assert abs(slope-1) < eps
        print(f"PASS  phase {eps:.0e} small-radius slope {slope:.8f}")


def test_product(M=12,a=4):
    for x,y,phi in ((0.,0.,1.),(.8,-1.3,pi), (1.25,2.8,1.1)):
        Om = grid(M,(x,y))
        time = (2*pi*np.arange(a*M)+phi)/(a*M)
        lap = (2*np.cosh(Om))[...,None] - 2*np.cos(time)
        pred = a*M*np.sum(Om)+2*np.log(abs(1-np.exp(-a*M*Om+1j*phi))).sum()
        assert_allclose(np.log(lap).sum(),pred,atol=1e-10)
    print("PASS  direct three-dimensional determinant versus twisted time product")


def test_su2():
    nodes,weights = np.polynomial.legendre.leggauss(76)
    rs = (nodes+1)*19
    ws = weights*19
    for a in (32,128,512):
        angular = []
        for ang in (0.,pi/4):
            v = np.array([np.cos(ang),np.sin(ang)])
            phi = np.array([a*diff(64,v*r/a) for r in rs])
            coeff = np.sum(ws*rs*np.exp(-phi)/(-np.expm1(-2*rs)))/(2*pi)
            angular.append(pi*coeff)
        print(f"PASS  SU(2) long-box coefficient a={a}, "
              f"two directions {angular[0]:.7f}, {angular[1]:.7f}")
    assert_allclose(angular,pi*pi/16,rtol=.003)


def test_su3():
    # Independently calculate the logarithmic quartic matrix coefficient
    # in ordered diagonal coordinates with normal Gaussian integration.
    det_diagonal = sqrt(3)/2
    torus = det_diagonal*(2*pi)**2
    group = sqrt(3)*pi**5
    simple_root_jac = 3.
    radial = 4*pi**4
    quartic = (2*pi)**6*(group/torus)/6*(det_diagonal/simple_root_jac)**3*radial
    assert_allclose(quartic,8*sqrt(3)*pi**13/27)
    center = 27*(2*pi)**-8*quartic/group
    angular = (torus**2/(6*(2*pi)**2))*radial/(2*pi)**6
    assert_allclose(center,angular)
    assert_allclose(center/4,1/128)
    print(f"PASS  SU(3) independent Lie and torus logarithm coefficients {center}, {angular}")


if __name__ == '__main__':
    test_product()
    test_phase()
    test_su2()
    test_su3()
