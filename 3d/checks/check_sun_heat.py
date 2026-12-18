"""Cylinder and thermal checks for sun_heat.tex, independent of the RG bounds."""
from itertools import combinations, product

import numpy as np
from numpy.testing import assert_allclose
from scipy.integrate import quad
from scipy.special import zeta

from check_sun_small import twist_data, logdet


def check_cylinder(H, P, angle):
    per = [H, H, P]
    v = np.prod(per)
    pts = np.array(list(product(*map(range,per))))
    d, curl, N, _, S = twist_data(per, [0., 0., angle])
    free = np.array(S.argmax(axis=0)).ravel()
    keep = np.stack([pts[:,0] != H-1, pts[:,1] != H-1,
                     np.ones(v,dtype=bool)])
    face = np.concatenate([keep[i]&keep[k] for i,k in combinations(range(3),2)])
    valid = keep.ravel()[free]
    assert valid.sum() == 2*v-2*H*P
    assert face.sum() == 3*v-4*H*P+P
    pin = S[:,valid]
    open_curl = curl[face] @ pin
    assert_allclose((N@pin).toarray(), 0.)
    assert_allclose((curl@d).toarray(), 0., atol=1e-12)
    Qsl = open_curl.getH() @ open_curl
    eig = np.linalg.eigvalsh(Qsl.toarray())
    assert eig.min() > 0.
    full_curl = curl @ S
    delta = (full_curl.getH()@ full_curl).toarray()
    delta[np.ix_(valid,valid)] -= Qsl.toarray()
    delta[np.ix_(~valid,~valid)] -= np.eye((~valid).sum())
    rank = np.linalg.matrix_rank(delta, tol=1.e-9)
    assert rank <= 8*H*P
    assert_allclose(logdet(Qsl), np.log(eig).sum(), atol=1.e-9)
    print(f"PASS  {H}×{H}×{P} phase {angle:.4g}, cylinder rank cost {rank}, "
          f"minimum Hessian eigenvalue {eig.min():.6g}")


def check_temporal():
    gen = np.random.default_rng(845)
    for P in (5, 12, 40, 120):
        for phi in (0., 1e-6, .98, np.pi):
            for k in gen.uniform(-np.pi, np.pi, size=(20,2)):
                omega = 2*np.arcsinh(np.linalg.norm(np.sin(k/2)))
                z = (2*np.pi*np.arange(P)+phi)/P
                Delta = 4*np.sum(np.sin(k/2)**2)+4*np.sin(z/2)**2
                expected = P*omega+2*np.log(abs(1-np.exp(-P*omega+1j*phi)))
                assert_allclose(np.log(Delta).sum(), expected, atol=5.e-11)
                assert np.log(Delta).sum()+5.e-11 >= P*omega+2*np.log(-np.expm1(-P*omega))
    print("PASS  twisted product and minimizing phase")


def bose(P):
    # Polar integration in the eight octants, after scaling spatial momentum by P.
    def angle(a):
        def rad(q):
            r = q/(2*P)
            Om = 2*P*np.arcsinh(np.hypot(np.sin(r*np.cos(a)),np.sin(r*np.sin(a))))
            return q*np.log(-np.expm1(-Om))
        return quad(rad,0,min(P*np.pi/np.cos(a),90),epsabs=1e-10)[0]
    return -8*quad(angle,0,np.pi/4,epsabs=1e-10)[0]/(2*np.pi)**2


def check_bose():
    ref = zeta(3)/(2*np.pi)
    prev = None
    for P in (8, 16, 32, 64, 128):
        val = bose(P)
        err = abs(val-ref)
        if prev is not None:
            assert .17 < err/prev < .28
        prev = err
        print(f"PASS  M={P:3d}, thermal coefficient {val:.9f}, limit {ref:.9f}")
    assert err < 2.e-5


if __name__ == '__main__':
    for H,P in ((4,3),(6,4)):
        for phi in (0.,1.e-9,1.2,np.pi):
            check_cylinder(H,P,phi)
    check_temporal()
    check_bose()
