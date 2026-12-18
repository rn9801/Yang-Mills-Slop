"""Finite checks for sun_energy.tex. Run with Python 3, NumPy and SciPy.

The largest check uses the full two-root predictor stencil at L=3 and J=6
in SU(3). Its purpose is to check identities and conventions, not bounds
uniform in the number of RG steps.
"""
from itertools import combinations, permutations

import numpy as np
from numpy.testing import assert_allclose
from scipy.linalg import expm, expm_frechet


RNG = np.random.default_rng(20261218)
L, J = 3, 6
R = (J+3)*L
SIDE = 2*R+1
SHAPE = (SIDE+L, SIDE, SIDE)
ETA = L**-3
ORDERS = tuple(permutations(range(3)))


def normal(shape):
    return RNG.standard_normal(shape) + 1j*RNG.standard_normal(shape)


def star(A):
    return A.conj().swapaxes(-1, -2)


def norm(A):
    return np.linalg.norm(A, axis=(-1, -2))/np.sqrt(2)


def mark(U):
    # The trace-free skew part.
    A = (U-star(U))/2
    return A-np.eye(A.shape[-1])*(np.trace(A, axis1=-2, axis2=-1)/A.shape[-1])[..., None, None]


def special(A):
    return A*np.exp(-1j*np.angle(np.linalg.det(A))/A.shape[-1])[..., None, None]


def su(q, batch=()):
    U, _ = np.linalg.qr(normal(batch+(q, q)))
    return special(U)


def polar(B):
    # Fixed q=3 small-field tests are all well inside this numerical margin.
    X, s, Y = np.linalg.svd(B)
    P = X @ Y
    assert np.max(abs(s-1)) < .05
    assert np.max(abs(np.linalg.det(P)-1)) < .05
    return special(P)


def lie_basis(q):
    basis = []
    for i, j in combinations(range(q), 2):
        for val in [1, 1j]:
            a = np.zeros((q, q), complex)
            a[i, j], a[j, i] = val, -val.conjugate()
            basis.append(a)
    for i in range(1, q):
        v = np.zeros(q)
        v[:i], v[i] = 1., -i
        basis.append(1j*np.sqrt(2/(i*(i+1)))*np.diag(v))
    return np.array(basis)


def metric_checks():
    for q in [2, 3, 4, 8, 20]:
        eye = np.eye(q)
        A = lie_basis(q)
        components = A.reshape(len(A), -1)
        assert_allclose((components @ star(components)).real/2, np.eye(q*q-1), atol=1e-12)
        mass = (A[:, :, 0] @ star(A[:, :, 0])).real
        expected = [0.]*(q*(q-2)) + [1.]*(2*q-2) + [2*(q-1)/q]
        assert_allclose(np.linalg.eigvalsh(mass), expected, atol=1e-12)
        assert_allclose(np.trace(mass), 2*(q*q-1)/q)
        for _ in range(8):
            U, S, T = su(q), su(q), su(q)
            assert_allclose(norm(U-eye)**2, q-np.trace(U).real)
            assert norm(mark(U)) <= norm(U-eye)+1e-13
            assert_allclose(mark(star(U)), -mark(U), atol=1e-14)
            assert_allclose(mark(S @ U @ star(S)), S @ mark(U) @ star(S), atol=1e-13)
            B = U + .0001*normal(U.shape)
            P = polar(B)
            assert_allclose(np.linalg.det(P), 1., atol=1e-13)
            assert_allclose(polar(S @ B @ star(T)), S @ P @ star(T), atol=2e-13)
            assert_allclose(polar(star(B)), star(P), atol=2e-13)
            assert_allclose(polar(B.conj()), P.conj(), atol=2e-13)
            Z = normal(U.shape)/q
            eps = 1e-5
            diff = (polar(eye+eps*Z)-polar(eye-eps*Z))/(2*eps)
            assert_allclose(diff, mark(Z), atol=1e-9)
        if q <= 4:
            A0 = .2*mark(normal((q, q)))
            J0 = np.array([expm(-A0) @ expm_frechet(A0, v, compute_expm=False) for v in A])
            j = np.linalg.det((components.conj() @ J0.reshape(len(A), -1).T).real/2)
            theta = np.linalg.eigvalsh(-1j*A0)
            j_exact = np.prod([np.sinc((x-y)/(2*np.pi))**2 for x, y in combinations(theta, 2)])
            assert_allclose(j, j_exact, atol=1e-12)
    W = np.exp(2j*np.pi/20)*np.eye(20)
    assert 0 < norm(W-np.eye(20)) < 1 and norm(mark(W)) < 1e-13
    print("PASS  Wilson chord, tangent projection, polar symmetries and derivatives")
    print("PASS  Haar differential, Casimir, stabilizer kernel and central SU(20) test")


def paths(links):
    # Ordered line prefix from the low endpoint of each axis.
    pref = []
    for axis, field in enumerate(links):
        current = np.moveaxis(field, axis, 0)
        P = np.empty_like(current)
        P[0] = np.eye(3)
        for j in range(1, len(P)):
            P[j] = P[j-1] @ current[j-1]
        pref.append(np.moveaxis(P, 0, axis))
    return pref


def frame(pref):
    # Apply the order-averaged path kernel twice, initially at the root.
    B = np.zeros_like(pref[0])
    B[R, R, R] = SIDE**3*np.eye(3)
    for _ in range(2):
        total = np.zeros_like(B)
        for order in ORDERS:
            A = B
            for i in order:
                A = np.mean(A @ star(pref[i]), axis=i, keepdims=True) @ pref[i]
            total += A
        B = total/6
    root = B[R, R, R]
    assert_allclose(root, star(root), atol=1e-12)
    w = polar(B)
    assert_allclose(w[R, R, R], np.eye(3), atol=1e-12)
    return w


def predict(links, h):
    pref = paths(links)
    left = slice(0, SIDE)
    right = slice(L, SIDE+L)
    f = frame([P[left] for P in pref])
    hframe = frame([P[right] for P in pref])
    x = f @ star(pref[0][left]) @ pref[0][right] @ star(hframe)
    line = np.array([1.])
    for _ in range(J):
        line = np.convolve(line, np.ones(L)/L)
    line = np.pad(line, (SIDE-len(line))//2)
    w = (line[:, None, None]*line[None, :, None]*line[None, None, :])[..., None, None]
    Q = polar((w*x).sum(axis=(0, 1, 2)))
    clipped = h/np.maximum(1, np.linalg.norm(h, axis=-2, keepdims=True)/ETA)
    H = L*(w*(f @ clipped[left])).sum(axis=(0, 1, 2))
    K = L*(w*(hframe @ clipped[right])).sum(axis=(0, 1, 2))
    assert max(np.linalg.norm(H), np.linalg.norm(K)) <= L*ETA + 1e-13
    return Q, H, K


def predictor_checks():
    A = lie_basis(3)[[0, 3, 7]]
    grid = np.moveaxis(np.indices(SHAPE, dtype=float), 0, -1) - R

    def scalar(X):
        return (np.cos(1+X) + .4j*np.sin(X-.2))[..., None]

    def link(X, i, eps):
        D, V = np.linalg.eigh(-1j*A[i])
        t = eps*np.cos(X[..., i] + X[..., (i+1)%3] - .3*i)
        return (V*np.exp(1j*t[..., None, None]*D)) @ star(V)

    errors = []
    for eps in [.002, .001, .0005]:
        links = [link(eps*(grid + .5*np.eye(3)[i]), i, eps) for i in range(3)]
        h = eps*scalar(eps*grid)
        Q, H, K = predict(links, h)
        x = L*eps*np.eye(3)[0]
        y = L*eps*scalar(np.zeros(3))
        z = L*eps*scalar(x)
        errors.append([norm(Q-link(x/2, 0, L*eps)), np.linalg.norm(H-y), np.linalg.norm(K-z)])
    errors = np.array(errors)
    rates = np.log2(errors[:-1]/errors[1:])
    assert np.all((rates > 2.8) & (rates < 3.2))
    print("PASS  Smooth SU(3) double path means and scalar frames", rates.round(4).tolist())
    h = normal(SHAPE+(3, 1))
    Q, H, K = predict(links, h)
    s = su(3, SHAPE)
    phase = np.exp(.4j)
    rotated = [s @ U @ star(np.roll(s, -1, axis=i)) for i, U in enumerate(links)]
    P, F, G = predict(rotated, phase*s @ h)
    S, T = s[R, R, R], s[L+R, R, R]
    assert_allclose(P, S @ Q @ star(T), atol=1e-12)
    assert_allclose(F, phase*S @ H, atol=1e-12)
    assert_allclose(G, phase*T @ K, atol=1e-12)
    reverse = (slice(None, None, -1),)*3
    flipped = [star(np.roll(U[reverse], -1, axis=i)) for i, U in enumerate(links)]
    P, F, G = predict(flipped, h[reverse])
    assert_allclose(P, star(Q), atol=1e-12)
    assert_allclose(F, K, atol=1e-12)
    assert_allclose(G, H, atol=1e-12)
    print("PASS  Rough gauge, scalar phase, radial clipping and bond reversal")


if __name__ == "__main__":
    metric_checks()
    predictor_checks()
