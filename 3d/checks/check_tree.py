"""Independent checks on one Bloch cell of the 3D bare quadratic problem.

The test varies the permitted rooted predictor and the internal tree.  It
compares a restricted dense minimum against a pseudoinverse without a tree,
then against the coarse Schur formula.  Only finite-dimensional identities
are checked.  No numerical check here establishes a uniform gap.
"""
import itertools
import numpy as np
from numpy.testing import assert_allclose

L, J = 3, 6
R = (L - 1) // 2
SITES = tuple(itertools.product(range(-R, R + 1), repeat=3))
N = len(SITES)
ORDER = {x: i for i, x in enumerate(SITES)}
ROOT = ORDER[(0, 0, 0)]


def adjoint(A):
    return A.conj().T


def compare(A, B):
    assert_allclose(A, B, atol=5e-10, rtol=1e-9)


def weight_1d():
    w = np.ones(1)
    for _ in range(J):
        w = np.convolve(w, np.ones(L) / L)
    return tuple((i - len(w)//2, a) for i, a in enumerate(w))


def matrix_data(p, rng):
    q = np.expm1(1j * p)

    def locate(x):
        shift = tuple((int(v)+R)//L for v in x)
        res = tuple(int(v)-L*s for v, s in zip(x, shift))
        return ORDER[res], np.exp(1j * np.dot(p, shift))

    shifts = np.zeros((3, N, N), dtype=complex)
    for i, x in enumerate(SITES):
        for j in range(3):
            c = list(x)
            c[j] += 1
            pos, phase = locate(c)
            shifts[j, i, pos] = phase
    d = shifts - np.eye(N)
    grad = np.vstack(d)
    D = np.zeros((6*N, 4*N), dtype=complex)
    for row, (i, j) in enumerate(itertools.combinations(range(4), 2)):
        D[row*N:(row+1)*N, j*N:(j+1)*N] = d[i]
        if j < 3:
            D[row*N:(row+1)*N, i*N:(i+1)*N] = -d[j]
    K = adjoint(D) @ D

    avg = np.zeros(N, complex)
    psi = np.zeros(3*N, complex)
    for xyz in itertools.product(weight_1d(), repeat=3):
        x = [val for val, _ in xyz]
        weight = np.prod([a for _, a in xyz])
        pos, phase = locate(x)
        avg[pos] += weight*phase
        # An admissible noncanonical derivative, one path per offset.
        c = [0, 0, 0]
        for j in rng.permutation(3):
            sign = -1 if x[j] < 0 else 1
            for _ in range(abs(x[j])):
                if sign < 0:
                    c[j] -= 1
                k, phase = locate(c)
                psi[j*N+k] -= weight * sign * phase
                if sign > 0:
                    c[j] += 1
        assert c == x
    Q = np.zeros((4, 4*N), complex)
    for j in range(3):
        Q[j, j*N:(j+1)*N] = sum(avg @ np.linalg.matrix_power(shifts[j], s)
                                for s in range(L))
    Q[3, 3*N:] = L*avg
    Qr = Q.copy()
    Qr[:3, :3*N] += np.outer(q, psi)
    compare(Q[:3, :3*N] @ grad, np.outer(q, avg))
    compare(Qr[:3, :3*N] @ grad, np.outer(q, np.eye(N)[ROOT]))
    compare(psi @ grad, np.eye(N)[ROOT]-avg)
    compare(D[:, :3*N] @ grad, 0)
    return K, D, grad, Q, Qr, psi


def random_tree(rng):
    tree = []
    for x in SITES:
        if any(x):
            j = int(rng.choice(np.flatnonzero(x)))
            c = list(x)
            if x[j] > 0:
                c[j] -= 1
            tree.append(j*N+ORDER[tuple(c)])
    assert len(set(tree)) == N-1
    return tree


def run(p, kap, rng):
    K, D, grad, Q, Qr, psi = matrix_data(p, rng)
    v = np.eye(4)
    q = np.r_[np.expm1(1j*p), 0]
    if np.any(p):
        # Compute the auxiliary covariance in position basis.
        delta = adjoint(grad) @ grad
        G = v/kap + (Q @ np.kron(v, np.linalg.inv(delta)) @ adjoint(Q))/L
        invg = np.linalg.inv(G)
        w = invg @ q
        Kp = invg - np.outer(w, np.conj(w)) / np.vdot(q, w)
    else:
        Kp = np.zeros_like(v)

    centered = K + (kap/L)*adjoint(Q) @ Q
    a0 = np.linalg.lstsq(np.vstack([D, np.sqrt(kap/L)*Q]),
                         np.vstack([np.zeros((D.shape[0],4)), np.sqrt(kap/L)*v]),
                         rcond=1.e-11)[0]
    compare(centered @ a0, (kap/L)*adjoint(Q))
    compare(kap*(v - Q @ a0), Kp)
    prec = K + (kap/L)*adjoint(Qr) @ Qr
    eval_min = np.inf
    for _ in range(5):
        tree = random_tree(rng)
        idx = np.delete(np.arange(4*N), tree)
        compressed = prec[np.ix_(idx, idx)]
        lo = np.linalg.eigvalsh(compressed)[0]
        assert lo > 1e-5
        eval_min = min(eval_min, lo)
        atr = np.zeros_like(a0)
        atr[idx] = np.linalg.solve(compressed, (kap/L)*adjoint(Qr)[idx])
        compare(D @ atr, D @ a0)
        compare(Qr @ atr, Q @ a0)
        compare(K @ atr, adjoint(Qr) @ Kp / L)
        compare(prec @ atr, (kap/L)*adjoint(Qr))

        # Solve the root and tree equations for phi independently.
        phi = np.linalg.solve(
            np.vstack([np.eye(N)[ROOT], grad[tree]]),
            np.vstack([-psi @ a0[:3*N], -a0[tree]]))
        shifted = a0.copy()
        shifted[:3*N] += grad @ phi
        compare(shifted, atr)
        cut = rng.permutation(idx)[:len(idx)//3]
        assert np.linalg.eigvalsh(prec[np.ix_(cut, cut)])[0] >= lo-1e-10
    return eval_min


if __name__ == "__main__":
    rng = np.random.default_rng(123671)
    pts = [np.zeros(3), np.array([0., np.pi, 0.]),
           np.repeat(np.pi, 3), np.array([0.017, -0.033, 0.025]),
           rng.uniform(-np.pi, np.pi, 3)]
    for p in pts:
        low = min(run(p, kap, rng) for kap in [0.125, 3.75, 35])
        print("PASS  p =", np.round(p, 5), "sampled minimum", round(low, 7))
