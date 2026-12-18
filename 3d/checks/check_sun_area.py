"""Check the pressure proof on a small positive kernel with a gauge projection."""
import numpy as np
from numpy.linalg import matrix_power
from numpy.testing import assert_allclose


def check(k, m, delta):
    rng = np.random.default_rng(511)
    dim = 6
    # Global gauge inversion on three pairs of plane states.
    flip = np.eye(dim)[::-1]
    proj = (np.eye(dim) + flip) / 2
    d = rng.uniform(0.1, 1, (dim, dim))
    d = (d + flip @ d @ flip) / 2 + np.eye(dim) * 5
    raw = d @ d.T
    j = proj @ d
    t = proj @ raw
    assert_allclose(j @ j.T, t)
    assert_allclose(proj @ t, t)
    if not delta:
        j = np.eye(dim)
    n = 2 * m + delta
    p = m - 2 * k
    b = rng.normal(size=(dim, dim))
    b = (b + flip @ b @ flip) / 2
    u = b - b.T
    # The antisymmetric observation vanishes after integrating the middle plane.
    ratio = (b @ raw) / raw
    dual = (b.T @ raw) / raw
    assert_allclose(((ratio[:, :, None] - dual[:, None, :])
                     * raw[:, :, None] * raw[:, None, :]).sum(axis=0),
                    0, atol=5e-12)
    power = lambda a: matrix_power(t, a)
    z = lambda a: np.trace(power(a))
    length = power(m) @ j
    joint = np.einsum("xz,xy,yw,wz->xzyw", length, power(k), power(p),
                      power(k) @ j) / z(n)
    x = joint.sum(axis=(2, 3))
    y = joint.sum(axis=(0, 1))
    assert_allclose(x, length**2 / z(n))
    assert_allclose(joint.sum(), 1)
    independent = x[:, :, None, None] * y[None, None, :, :]
    info = np.sum(joint * np.log(joint / independent))
    alt = x[:, :, None, None] * (power(p)**2 / z(2*p))[None, None, :, :]
    rhs = z(2*k) * z(2*k + delta) * z(2*p) / z(n)
    assert_allclose((joint**2 / alt).sum(), rhs)
    assert -1e-12 < info < np.log(rhs) + 1e-12
    phi = (u @ length) / length
    g = (u @ power(p)) / power(p)
    val = np.einsum("xzyw,xz,yw->", joint, phi, g)
    trace = np.trace(u.T @ power(k) @ u @ power(n - k)) / z(n)
    assert_allclose(val, trace, atol=1e-12)
    assert trace > 0
    print(f"N={n}, k={k}  mutual information {info:.8f}, bound {np.log(rhs):.8f}")


if __name__ == "__main__":
    for parity in (0, 1):
        for k in (1, 2, 4):
            check(k, 2 * k + 4, parity)
