"""Test SU(q) mass, current and separated mixed-response formulas.

The coupling satisfies 8 lambda = 1. All Fourier inversions are classical.
These tests do not simulate or assume an infinite-volume state.
"""
import numpy as np
from numpy.testing import assert_allclose
from check_interaction import reference, compute


def algebra(q):
    """Real orthonormal basis for the trace metric of the manuscript."""
    units = np.eye(q, dtype=complex)
    for j in range(q):
        for i in range(j):
            z = np.outer(units[i], units[j])
            yield z - z.T
            yield 1j * (z + z.T)
    for j in range(1, q):
        yield 1j * np.diag([1] * j + [-j] + [0] * (q-j-1)) * np.sqrt(2/(j*(j+1)))


def check_mass(q):
    a = np.array(list(algebra(q)))
    gram = np.einsum('aij,bij->ab', a.conj(), a).real/2
    assert_allclose(gram, np.eye(q*q-1), atol=2e-14)
    image = a[:, :, -1]
    m = (image @ image.conj().T).real
    target = [0] * (q*(q-2)) + [1] * (2*q-2) + [2*(q-1)/q]
    assert_allclose(np.linalg.eigvalsh(m), target, atol=2e-14)
    casimir = -sum(x @ x for x in a)
    assert_allclose(casimir, np.eye(q)*2*(q*q-1)/q, atol=2e-14)
    j = a[:, -1, -1].imag
    assert_allclose(m @ j, j/alpha(q), atol=1e-13)
    assert_allclose(np.dot(j, j), 1/alpha(q))
    # At zero momentum restrict to the positive mass line.
    for p in (np.zeros(3), np.array([.2, .8, -.1]), np.array([2., .3, 1.5])):
        curl2 = (p @ p)*np.eye(3)-np.outer(p,p)
        full = np.kron(m, np.eye(3)) + np.kron(np.eye(len(m)), curl2)
        channel = np.kron(j[:, None], np.eye(3))
        closed = (np.eye(3)+alpha(q)*np.outer(p,p))/(1+alpha(q)*(p @ p))
        assert_allclose(channel.T @ np.linalg.pinv(full, hermitian=True) @ channel,
                        closed, atol=3e-13)
    print(f"SU({q}) residual dimension {q*(q-2)}, diagonal mass {1/np.sqrt(alpha(q)):.8g}")


def alpha(q):
    return q/(2*(q-1))


def check_response(q):
    target = reference(128, rank=q)
    assert target[0] > 0 and target[1] < 0
    assert_allclose(target, reference(80, rank=q), rtol=1e-9)
    fine = compute(144, rank=q)
    assert_allclose(fine[:2], target, rtol=.06)
    assert_allclose(fine[2:].sum(), target[1], rtol=.07)
    assert abs(fine[2]) < .06*abs(fine[3])
    print(f"SU({q}) continuum JJ and OJJ {target}, finite grid {fine[:2]}")


if __name__ == "__main__":
    for rank in [2, 3, 4, 5, 8]:
        check_mass(rank)
    for rank in [3, 5, 8]:
        check_response(rank)
