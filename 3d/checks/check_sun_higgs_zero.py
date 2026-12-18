"""Finite identities for sun_higgs_zero.tex and the scalar thermal block."""
from fractions import Fraction
from itertools import combinations, product

import numpy as np
from numpy.testing import assert_allclose
from scipy.linalg import expm
from scipy.sparse.linalg import splu

from check_sun_small import twist_data, logdet


def algebra(n, rng):
    a = rng.normal(size=(n, n))+1j*rng.normal(size=(n,n))
    a -= a.conj().T
    a -= np.eye(n)*np.trace(a)/n
    a /= np.linalg.norm(a)
    return a


def test_scalar(shape):
    V = np.prod(shape)
    pts = np.array(list(product(*map(range,shape))))
    d, curl, *_ = twist_data(shape, [0.,0.,0.])
    P = d[:,1:]
    lap = (P.getH() @ P).tocsc()
    freq = 2*np.pi*pts/shape
    symbol = 4*np.sum(np.sin(freq/2)**2, axis=-1)
    assert_allclose(logdet(lap), np.log(symbol[1:]).sum()-np.log(V), atol=1e-10)
    for i in range(3):
        face = np.zeros(3*V, complex)
        face[i*V:(i+1)*V] = pts[:,i]==shape[i]-1
        harmonic = np.zeros_like(face)
        harmonic[i*V:(i+1)*V] = 1/shape[i]
        rhs = P.getH()@face
        z = -splu(lap).solve(rhs)
        assert_allclose(face+P@z, harmonic, atol=1.e-12)
        assert_allclose(curl@face, 0., atol=1.e-12)
        assert_allclose(np.linalg.norm(harmonic)**2, V/shape[i]**2)
    print('PASS  pinned scalar cofactor and wrap harmonic projection', shape)


def test_exponent(n, rng, M=31):
    c = np.array([1.,2.,2.])
    v = np.prod(c)
    V = v*M**3
    A = np.array([algebra(n, rng) for _ in range(3)])
    z = rng.normal(size=n)+1j*rng.normal(size=n)
    q = .875

    def action(X, u, shape):
        comm = sum(np.linalg.norm(X[i]@X[k]-X[k]@X[i])**2 /
                   (shape[i]**2*shape[k]**2*2)
                   for i,k in combinations(range(3),2))
        pair = sum(np.linalg.norm(X[i]@u)**2/shape[i]**2 for i in range(3))
        return .5*(comm+pair)+q*np.linalg.norm(u)**4

    for x in (1e-7,1e-15,1e-50):
        scale = (x*x*M)**.25
        Y = scale*A
        h = scale*z/M
        assert_allclose((V/x**2)*action(Y,h,M*c), v*action(A,z,c), rtol=1e-12)
    for radius in (1.e-2,1.e-3,1.e-4):
        G = expm(radius*A[0])
        F = expm(radius*A[1])
        comm = G@F@G.conj().T@F.conj().T-np.eye(n)
        error = np.linalg.norm(comm-radius**2*(A[0]@A[1]-A[1]@A[0]))
        assert error < 5*radius**3
        assert np.linalg.norm((G-np.eye(n)-radius*A[0])@z) < 2*radius**2*np.linalg.norm(z)
    print('PASS  scaled central action with matrix-scalar coupling, SU(%s)' % n)


def test_exponents():
    for n in range(2,100):
        a,h = n*n-1, 2*n
        beta = min(2*(n*n-n),Fraction(3*a,2))
        assert 3*a-2*beta <= 1
        outer = -2*a-h+beta+n+1-Fraction(2,16)
        inner = -Fraction(a+h,2)
        assert outer-inner >= Fraction(3,8)
        gauge = -a + Fraction(3*a,4)
        scalar = -Fraction(h,2) + Fraction(h,4)
        assert gauge+scalar == -Fraction(a+h,4)
        scale = Fraction(3*h,2)-(a+h)+Fraction(3*a-3*h,4)
        assert scale == -Fraction(a+h,4)
    print('PASS  integrability, suppression and shape scaling exponents at ranks 2..99')


if __name__ == '__main__':
    test_exponents()
    rng = np.random.default_rng(1582)
    for shape in ((3,4,5),(4,4,4),(6,7,8)):
        test_scalar(shape)
    for n in (2,3,4,7):
        test_exponent(n,rng)
