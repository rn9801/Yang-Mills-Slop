"""Finite checks of the Landau determinant identity in formal.tex.

Python 3, NumPy, SciPy.  The blocking derivative differs from the
specific predictor of energy.tex by a rooted transverse linear map.
Only Q_r d = d_prime R, for root restriction R, and the associated
scalar correction are used in the determinant comparison.
We use two such maps to test the algebra. No assertion on uniform
bounds or the continuum limit follows from these finite checks.
"""
from __future__ import annotations

import itertools
import numpy as np
from scipy.linalg import block_diag, null_space, solve
from numpy.testing import assert_allclose


def logdet2(a):
    """Coefficient of t**2 in log det(A0+t A1+t**2 A2)."""
    a0, a1, a2 = a
    x1 = solve(a0, a1, assume_a="pos")
    x2 = solve(a0, a2, assume_a="pos")
    return np.trace(x2 - 0.5 * x1 @ x1)


def adj(x):
    return x.conj().T


def schur(coefficients, n):
    """Coefficientwise Schur complement through degree two."""
    a = [x[:n, :n] for x in coefficients]
    b = [x[:n, n:] for x in coefficients]
    c = [x[n:, n:] for x in coefficients]
    y = []
    out = []
    for i in range(3):
        rhs = b[i] - sum(a[j] @ y[i-j] for j in range(1, i+1))
        y.append(solve(a[0], rhs, assume_a='pos'))
        out.append(c[i] - sum(adj(b[j]) @ y[i-j] for j in range(i+1)))
    return a, out


def tree_columns(residues, field_dim, axis_order):
    mask = np.ones((len(residues), field_dim), bool)
    pos = {tuple(r): j for j, r in enumerate(residues)}
    for vertex in residues:
        for axis in axis_order:
            # Parent of vertex lies one step closer to origin.
            if vertex[axis] == 0:
                continue
            lower = vertex.copy()
            if lower[axis] > 0:
                lower[axis] -= 1
            mask[pos[tuple(lower)], axis] = False
            break
    assert mask.sum() == len(residues)*(field_dim-1)+1
    return mask.ravel()


def landau(q):
    """Three potential directions and a single Goldstone direction."""
    return block_diag(null_space(q.conj()[None, :]), np.eye(1))


def trial(rng, l, p, *, lam, kappa, j, extra=True):
    """One nonzero coarse momentum fiber, gauge + Goldstone + radial."""
    p = np.asarray(p, float)
    residues = np.array(list(itertools.product(
        range(-(l//2), l//2+1), repeat=3
    )))
    n = l**3
    k = (p[None, :] + 2*np.pi * residues) / l
    q = np.expm1(1j*k)
    qc = np.expm1(1j*p)
    assert np.all(np.abs(q) > 0)
    delta = np.sum(abs(q)**2, axis=1)
    e = qc[None, :] / q
    b = np.prod(np.sin(l*k/2)/(l*np.sin(k/2)), axis=1)**j
    # Parent root fixed. Qr d = d' R, psi d = R-Q0.
    psi = (1-b[:, None])*q.conj()/delta[:, None]
    if extra:
        u = rng.normal(size=q.shape) + 1j*rng.normal(size=q.shape)
        residual = u - np.sum(u*q, axis=1)[:, None]*q.conj()/delta[:, None]
        psi += 0.01*residual
    assert_allclose(np.sum(psi*q, axis=1), 1-b, atol=2e-13)
    f = np.exp(1j*residues @ k.T)/np.sqrt(n)
    assert_allclose(f@adj(f), np.eye(n), atol=1e-13)
    # A field in this basis has fine norm sum_l |a_l|**2.
    q0 = np.zeros((4, 4*n), complex)
    q1 = np.zeros_like(q0)
    gauge = np.zeros((4*n, n), complex)
    higgs = np.zeros_like(gauge)
    fine = [np.zeros((4*n, 4*n), complex) for _ in range(3)]
    for a in range(n):
        off = 4*a
        sl = slice(off, off+3)
        q0[:3, sl] = np.diag(b[a]*e[a]) + np.outer(qc, psi[a])
        q0[3, off+3] = l*b[a]
        q1[3, sl] = -l*psi[a]
        gauge[sl, a] = -q[a]
        higgs[off+3, a] = 1
        fine[0][sl, sl] = delta[a]*np.eye(3) - np.outer(q[a], q[a].conj())
        fine[0][off+3, off+3] = delta[a]
        fine[1][sl, off+3] = q[a]
        fine[1][off+3, sl] = q[a].conj()
        fine[2][sl, sl] = np.eye(3)
        fine[2][off+3, off+3] = 4*lam
    q0 /= np.sqrt(n)
    q1 /= np.sqrt(n)
    root = np.ones((1, n))/np.sqrt(n)
    assert_allclose(q0@gauge, np.vstack([-qc[:, None]@root, 0*root]), atol=1e-12)
    assert_allclose(q1@gauge+q0@higgs, np.vstack([np.zeros((3,n)), l*root]), atol=1e-12)
    for i in range(3):
        identity = fine[i] @ gauge
        if i:
            identity += fine[i-1] @ higgs
        assert_allclose(identity, 0, atol=2e-12)
    noise0 = np.hstack([-q0, np.eye(4)])
    noise1 = np.hstack([-q1, np.zeros((4,4))])
    noise = [adj(noise0)@noise0, adj(noise0)@noise1+adj(noise1)@noise0, adj(noise1)@noise1]
    joint = [block_diag(x, np.zeros((4,4))) + (kappa/l)*y
             for x,y in zip(fine,noise)]

    # One radial scalar is independent of this gauge block.
    vr = np.hstack([-l*b/np.sqrt(n), 1.0])
    radial = [np.diag(np.r_[delta, 0.0]) + (kappa/l)*np.outer(vr, vr),
              np.zeros((n+1,n+1)), 12*lam*np.diag(np.r_[np.ones(n),0.0])]
    ra,rs = schur(radial,n)
    r1,r2 = logdet2(ra),logdet2(rs)
    assert_allclose(r1+r2,12*lam*np.sum(1/delta),rtol=2e-10)
    results = []
    for order in [(0,1,2),(2,1,0)]:
        m = tree_columns(residues, 4, order)
        fine_tree = np.kron(adj(f), np.eye(4))[:,m]
        select = block_diag(fine_tree, landau(qc))
        sliced = [adj(select)@x@select for x in joint]
        a,s = schur(sliced, fine_tree.shape[1])
        u1,u2 = logdet2(a),logdet2(s)
        assert_allclose(u1+u2,(2+4*lam)*np.sum(1/delta),rtol=2e-10)
        lhs = (3*(u1+u2)+r1+r2)/2
        rhs = (3+12*lam)*np.sum(1/delta)
        assert_allclose(lhs,rhs,rtol=2e-10)
        results.append([(3*u1+r1)/(2*l*l), (3*u2+r2)/(2*l*l)])
    assert_allclose(*results,rtol=5e-10,atol=5e-10)
    return np.real_if_close(results[0])


def main():
    rng = np.random.default_rng(932571)
    for l in [3,5]:
        for extra in [False,True]:
            for p in [[0.13,-0.766,1.78],[2.9,0.071,-2.01],[-0.09,0.2,0.43]]:
                vals = trial(rng,l,p,lam=.165,kappa=1.51,j=6,extra=extra)
                print(f"PASS  L={l}, p={p}, transverse perturbation={extra}, two rooted trees. "
                      f"Conditional and Schur contributions {vals}")


if __name__ == "__main__":
    main()
