"""Finite checks of the midpoint time tilt and its comparison to a site tilt.

Coordinates come from untruncated flat symbols. A finite test cannot
establish uniform convergence or an interacting sharp mass gap.
"""
from itertools import product
import numpy as np
from numpy.testing import assert_allclose


def alias_law(P, p):
    aliases = np.arange(-(P//2), (P//2)+1)
    k = (p+2*np.pi*aliases)/P
    return (np.sinc(P*k/(2*np.pi))/np.sinc(k/(2*np.pi)))**2


def covariance(p, L, u, kappa, J=6):
    G = np.zeros(4, dtype=complex)
    for j in range(u + 1):
        P = L**j
        aliases = np.array(list(product(range(-(P//2),P//2+1), repeat=3)))
        k = (p[None,:]+2*np.pi*aliases)/P
        a = (np.sinc(P*k/(2*np.pi))/np.sinc(k/(2*np.pi)))**2
        w = np.prod(a, axis=1)**J/P**2
        if j == u:
            w = w/(4*np.sum(np.sin(k/2)**2, axis=1))
        else:
            w = w/kappa
        G[:3] += np.sum(w[:,None]*a, axis=0)
        G[3] += np.sum(w)
    return G


def symbols(p, L, u, kap):
    G = covariance(p, L, u, kap)
    q = 2*np.sin(p/2)
    d = q/G[:3]
    rho = q @ d
    K = np.diag(1/G[:3])-np.outer(d,d)/rho
    S = np.diag(1/G[:3]/G[3]/rho)
    sigma = 10 if u else 0
    invS = np.linalg.inv(S)
    mS = np.linalg.inv(invS+sigma*invS@((q@q)*np.eye(3)-np.outer(q,q))@invS)
    return G,K,S,mS


def check_alias():
    for P, p in product((1,3,5,7,11,15), np.linspace(-np.pi, np.pi, 51)):
        a = alias_law(P, p)
        assert_allclose(np.sum(a), 1, atol=2e-14)
        assert_allclose(np.sum(a*(1-a)),
                        (1-P**-2)*(2*np.sin(p/2))**2/6, atol=2e-14)
    print("PASS  One-axis triangular-filter identity")


def check_form():
    rng = np.random.default_rng(10742)
    for it in range(64):
        p = rng.uniform(-np.pi, np.pi, size=3)
        kap = 10**rng.uniform(-3,15)
        L,u = (3,1) if it < 20 else (3,2)
        G,K,S,mS = symbols(p,L,u,kap)
        assert np.all(G[:3].real/G[3].real >= 1-(2*np.sin(p/2))**2/6-1.e-13)
        q = 2*np.sin(p/2)
        assert_allclose(G[3]*(q@mS@q), 1, rtol=5.e-10, atol=5.e-10)
        n = rng.normal(size=3)
        n /= np.linalg.norm(n)
        c = n*np.cos(p/2)
        a = rng.normal(size=3)+1j*rng.normal(size=3)
        wedge = sum(abs(c[i]*a[j]-c[j]*a[i])**2/(G[i]*G[j]*(q@(q/G[:3])))
                    for i in range(3) for j in range(i+1,3))
        assert wedge.real <= np.vdot(a,S@a).real*(1+1.e-12)
        assert (G[3]*(c@K@c)).real <= 1+1.e-12
    print("PASS  Weighted wedge and longitudinal inequalities")


def corner():
    r = 1.e-3
    alpha = 0.9*r
    p = np.repeat(np.pi,3)
    q = 2*np.sin(p/2)
    z = p+np.array([1j*alpha,0,0])
    kap = 1.e15
    G0,K0,_,_ = symbols(p,3,1,kap)
    _,K,_,S = symbols(z,3,1,kap)
    A = K+r*r*S
    phase = np.diag(np.exp(0.5j*z))
    Asite = phase@A@np.linalg.inv(phase)
    qsite = np.exp(0.5j*p)*q
    midpoint = np.vdot(q,A@q).real*G0[3].real/r**2
    site = np.vdot(qsite,Asite@qsite).real*G0[3].real/r**2
    print("corner G4 K11 =", (G0[3]*K0[0,0]).real)
    print("scaled longitudinal real part, alpha = 0.9 r")
    print("site", site, "midpoint", midpoint)
    assert site < 0 < midpoint
    print("PASS  Site-tilt obstruction at large kappa and midpoint remedy")


if __name__=="__main__":
    check_alias()
    check_form()
    corner()
