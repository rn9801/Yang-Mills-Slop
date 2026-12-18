"""Finite checks of the terminal identities in infrared.tex, using NumPy.

These examples test algebra and normalizations on a small lattice. They
do not establish convergence, uniform estimates or a spectral gap.
"""
from itertools import product
from math import comb

import numpy as np
from numpy.testing import assert_allclose


def _quat_mul(p, q):
    u, v = p[..., :1], q[..., :1]
    a, b = p[..., 1:], q[..., 1:]
    return np.concatenate((u * v - np.sum(a*b, axis=-1, keepdims=True),
                           u*b + v*a + np.cross(a, b)), axis=-1)


def _quat_inv(p):
    # For unit quaternions.
    return p * np.array([1., -1., -1., -1.])


def _quat_exp(a):
    t = np.linalg.norm(a, axis=-1, keepdims=True)
    return np.concatenate((np.cos(t), np.sinc(t/np.pi)*a), axis=-1)


def _operators(n):
    sites = np.arange(n**3).reshape((n,)*3)
    fwd = np.stack([np.roll(sites, -1, axis=i).ravel() for i in range(3)], axis=1)
    grad = np.eye(n**3)[fwd] - np.eye(n**3)[:, None, :]
    arrays = np.eye(3*n**3).reshape(n**3, 3, 3*n**3)
    curl = np.stack([arrays[:, i] + arrays[fwd[:, i], j]
                     - arrays[fwd[:, j], i] - arrays[:, j]
                     for i, j in ((0, 1), (1, 2), (2, 0))], axis=1)
    return fwd, grad, curl


def check_terminal():
    n = 3
    r, lam = 0.67, 0.51
    m = n**3
    rng = np.random.default_rng(841792)
    fwd, grad, curl = _operators(n)
    grad, curl = grad.reshape(3*m, m), curl.reshape(3*m, 3*m)
    assert_allclose(curl @ grad, 0, atol=1e-14)
    # Ordering u for all sites, then A for each directed positive link.
    hess = np.zeros((10*m, 10*m))
    hess[:m, :m] = grad.T @ grad + 8*lam*r*r*np.eye(m)
    hess[m:, m:] = np.kron(curl.T @ curl + r*r*np.eye(3*m), np.eye(3))
    assert_allclose(np.linalg.eigvalsh(hess)[0], min(8*lam, 1)*r*r, atol=1e-13)

    def split(field):
        return field[:m], field[m:].reshape(m, 3, 3)

    def action(field, z, xi):
        u, a = split(field)
        s = r+u
        links = _quat_exp(a)
        faces = [_quat_mul(_quat_mul(links[:, i], links[fwd[:, i], j]),
                           _quat_inv(_quat_mul(links[:, j], links[fwd[:, j], i])))
                 for i, j in ((0, 1), (1, 2), (2, 0))]
        gauge = np.sum((np.array(faces)-[1., 0., 0., 0.])**2)/2
        diff = links*s[fwd, None]
        diff[:, :, 0] -= s[:, None]
        pot = lam*np.sum((s*s-r*r)**2)
        current = s[:, None, None]*links[..., 1:]*s[fwd, None]
        return gauge + np.sum(diff**2)/2 + pot - z@(s*s) - np.sum(xi*current)

    x = rng.normal(size=10*m)
    x /= np.linalg.norm(x)
    h = 0.0002
    zero = np.zeros(m)
    assert_allclose((action(h*x, zero, 0)+action(-h*x, zero, 0))/h**2,
                    x@hess@x, rtol=1e-8)
    print('PASS  terminal unitary-gauge Hessian and vector mass')

    # A principal compression, affine shift, and finite polynomial Gaussian map.
    frozen_sites = np.array([0, 4])
    frozen = np.r_[frozen_sites, (m+9*frozen_sites[:, None]+np.arange(9)).ravel()]
    active = np.setdiff1d(np.arange(10*m), frozen)
    p = hess[np.ix_(active, active)]
    f = hess[np.ix_(active, frozen)] @ x[frozen]
    c0, order = 18., 23
    eye = np.eye(len(active))
    t = eye-p/c0
    t0 = np.eye(10*m)-hess/c0
    ev, ev0 = np.linalg.eigvalsh(t), np.linalg.eigvalsh(t0)
    assert 0 <= ev0.min() and ev0.max() < 1
    ginv, mat = eye.copy(), eye.copy()
    power = eye
    partial_trace = 0.
    for j in range(1, order+1):
        power = power @ t
        ginv += power
        mat += (comb(2*j, j)/4**j)*power
        partial_trace += np.sum(ev**j)/j
        trace_drop = np.sum(ev0**j)-np.sum(ev**j)
        assert -1e-10 <= trace_drop <= len(frozen)+1e-10
    ginv /= c0
    mat /= np.sqrt(c0)
    shift = -ginv @ f
    z = rng.normal(size=len(active))
    g = 0.074
    a = shift+g*mat@z
    delta = mat@p@mat-eye
    quadratic = lambda y: (y@p@y/2+y@f)
    rhs = (z@z+z@delta@z)/2 + z@mat@(eye-p@ginv)@f/g + quadratic(shift)/g**2
    assert_allclose(quadratic(a)/g**2, rhs, atol=1e-10)
    full_trace = -np.log1p(-ev).sum()
    assert full_trace >= partial_trace
    det_formula = (-len(active)*np.log(c0) + partial_trace
                   + (full_trace-partial_trace) + np.linalg.slogdet(eye+delta)[1])/2
    assert_allclose(np.linalg.slogdet(mat)[1], det_formula, atol=1e-10)
    print('PASS  frozen Gaussian square, trace rank bound and determinant')

    # One scalar and two vector probes. Their supports are disjoint.
    scalar = np.eye(m)[0]
    b = np.zeros((m, 3, 3))
    c = np.zeros_like(b)
    b[1, 0, 1] = 1
    c[2, 0, 1] = 1
    assert len({0, 1, fwd[1, 0], 2, fwd[2, 0]}) == 5
    rhs = np.zeros((10*m, 3))
    rhs[:m, 0] = 2*r*scalar
    rhs[m:, 1] = r*r*b.ravel()
    rhs[m:, 2] = r*r*c.ravel()
    responses = np.linalg.solve(hess, rhs)
    u = split(responses[:, 0])[0]
    v, w = [split(responses[:, i])[1] for i in (1, 2)]
    # Tree tensor from two current second derivatives and the D^3 S term.
    expected = r*np.sum((u[:, None, None]+u[fwd, None])*(b*w+c*v-v*w))

    def mixed(step):
        # Stationarity makes the linear response sufficient through degree 3.
        ans = 0.
        for signs in product((-1., 1.), repeat=3):
            y = step*np.array(signs)
            ans -= np.prod(signs)*action(responses@y, y[0]*scalar, y[1]*b+y[2]*c)
        return ans/(2*step)**3

    observed = (4*mixed(0.002)-mixed(0.004))/3
    assert abs(expected) > 1e-7
    assert_allclose(observed, expected, rtol=1e-6, atol=5e-10)
    print('PASS  cubic stationary response for disjoint probes', f'({expected:.9f})')


if __name__ == '__main__':
    check_terminal()
