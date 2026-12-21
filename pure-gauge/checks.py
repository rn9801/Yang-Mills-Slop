"""Finite checks for the two U(N) papers and the SU(N) growing-scales note.

Run with python3 -B pure-gauge/checks.py from the repository root.
The checks separate exact rational incidence tests from numerical matrix
tests. They give no bounds uniform in rank, volume or the number of scales.
"""
from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import cos, exp, floor, log, pi, sin, sqrt

import numpy as np
from numpy.testing import assert_allclose
from scipy.linalg import expm, logm


def require(condition, description):
    if not condition:
        raise ValueError(description)


def cube_test():
    """Appendix C and the six path products of the compact flux argument."""
    rng = np.random.default_rng(2943)
    orders = ("123", "132", "312", "321", "231", "213", "123")
    for rank in (1, 2, 5, 8):
        identity = np.eye(rank, dtype=complex)
        edges = {}
        for mask in range(8):
            for axis in (1, 2, 4):
                if not mask & axis:
                    raw = rng.normal(size=(rank, rank)) + 1j * rng.normal(size=(rank, rank))
                    h = raw + raw.conj().T
                    edges[mask, axis] = expm(0.12j * h / np.linalg.norm(h, 2))
        paths = []
        for order in orders:
            u = identity
            vertex = 0
            for digit in order:
                step = 1 << (int(digit) - 1)
                u = u @ edges[vertex, step]
                vertex |= step
            paths.append(u)
        faces = [a @ b.conj().T for a, b in zip(paths, paths[1:])]
        generators = [-1j * logm(face) for face in faces]
        assert_allclose(np.linalg.multi_dot(faces), identity, atol=1e-12)
        require(sum(np.linalg.norm(x, 2) for x in generators) < 2 * pi,
                "test matrices are outside the short-loop hypothesis")
        assert_allclose(sum(np.trace(x) for x in generators), 0, atol=2e-12)
        # The strict inequality matters. Take six identical rotations on
        # one complex line and identity on the orthogonal complement.
        x = np.diag([2 * pi / 6] + [0] * (rank - 1))
        assert_allclose(np.linalg.matrix_power(expm(1j * x), 6), identity, atol=1e-12)
        assert_allclose([6 * np.linalg.norm(x, 2), 6 * np.trace(x)], 2 * pi, atol=1e-12)
    print("PASS  six cube paths, trace cancellation and equality at one full turn")


def rarity_constants():
    """Step 2 of the two-slab note, evaluated at the least favourable rank."""
    delta = pi / 4
    b = 1 - cos(delta)
    require((2 / 16) * 2 * sin(delta / 2) <= b / 2, "cap loss")
    require(40 * b / 4 > log(16), "rank dependence in the cap estimate")
    rho = 14**2 * sqrt(6) * exp(-b * 10_000 / 192)
    require(rho < 1, "marked-component sum")
    print(f"PASS  cap and marked-edge constants at beta=10000, N=1 (rho={rho:.6g})")


def two_slabs():
    """Maxwell test on finite tori, keeping the harmonic zero mode explicit."""
    for d in (3, 4):
        for side in (7, 12):
            shape = (side,) * d
            sites = np.indices(shape)
            momenta = np.expm1(2j * pi * sites / side)
            lap = np.sum(abs(momenta) ** 2, axis=0)
            # beta K is the orthogonal projection onto images of the curl.
            # Independently compare its 12,12 entry with a least-squares solve.
            diag = np.divide(abs(momenta[0]) ** 2 + abs(momenta[1]) ** 2, lap,
                             out=np.zeros(shape), where=lap > 0)
            for k in [(0,) * d, (1,) * d, tuple(range(d)), (0, 0, 1) + (0,) * (d - 3)]:
                q = momenta[(slice(None),) + k]
                curl = np.zeros((d * (d - 1) // 2, d), dtype=complex)
                for row, (i, j) in enumerate(combinations(range(d), 2)):
                    curl[row, j], curl[row, i] = q[i], -q[j]
                proj = curl @ np.linalg.pinv(curl)
                assert_allclose(proj @ curl, curl, atol=1e-12)
                assert_allclose(proj[0, 0], diag[k], atol=1e-12)
            dist = np.minimum(sites, side - sites)
            for radius in (1, 2):
                f = (dist[0] <= radius).astype(float)
                g = (dist[2] <= radius).astype(float)
                # An exact curl on a torus has mean zero. The infinite-lattice
                # response 1 is approached only after the side grows at fixed R.
                expected = f - (2 * radius + 1) / side
                assert_allclose(np.fft.ifftn(diag * np.fft.fftn(f)), expected, atol=1e-12)
                assert_allclose(np.fft.ifftn(diag * np.fft.fftn(g)), 0, atol=1e-12)
    print("PASS  Maxwell projector and the two slab responses including the torus zero mode")


def floor_pairs(m, n):
    """Exact distribution of (floor(s*m), floor(s*n)) for one uniform s."""
    cuts = {Fraction(0), Fraction(1)}
    for width in (m, n):
        cuts.update(Fraction(k, width) for k in range(1, width))
    ordered = sorted(cuts)
    return [(floor(s * m), floor(s * n), t - s) for s, t in zip(ordered, ordered[1:])]


def spatial_flow():
    """Exact mean path of the determinant paper, Section 5."""
    for length in (1, 2, 3, 7, 8, 17, 32):
        current = defaultdict(Fraction)
        for j in range(length):
            choices = floor_pairs(min(j, length - j), min(j + 1, length - j - 1))
            for (z, zz, p), (w, ww, q) in product(choices, repeat=2):
                path = [(j, z, w), (j + 1, z, w), (j + 1, zz, w), (j + 1, zz, ww)]
                for a, b in zip(path, path[1:]):
                    if a == b:
                        continue
                    require(sum(abs(x - y) for x, y in zip(a, b)) == 1, "non-unit step")
                    edge = (a, b) if a < b else (b, a)
                    current[edge] += p * q if a < b else -p * q
        boundary = defaultdict(Fraction)
        for (a, b), amount in current.items():
            boundary[a] -= amount
            boundary[b] += amount
        nonzero = {x: v for x, v in boundary.items() if v}
        require(nonzero == {(0, 0, 0): -1, (length, 0, 0): 1}, "incorrect endpoints")
        energy = sum(v * v for v in current.values())
        # A regression bound for these samples only.
        require(0 < energy < 12, f"unexpected sample energy {energy} at R={length}")
    print("PASS  exact spatial flow, endpoints and sample energies at seven separations")


def static_potential():
    """Theorem 3.1 of the growing-scales note, in finite periodic volume.

    The coefficient without the Casimir is half the energy of a unit
    source and sink. Compare a grounded Poisson solve against Fourier sums.
    """
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import spsolve

    for space_dim in (2, 3, 4):
        side = 5
        sites = np.arange(side**space_dim).reshape((side,) * space_dim)
        rows = np.tile(sites.ravel(), 2 * space_dim)
        cols = np.concatenate([np.roll(sites, shift, axis=i).ravel()
                               for i in range(space_dim) for shift in (-1, 1)])
        count = sites.size
        adjacency = coo_matrix((np.ones(rows.size), (rows, cols)), shape=(count, count)).tocsr()
        lap = -adjacency
        lap.setdiag(2 * space_dim)
        k = 2 * pi * np.indices(sites.shape) / side
        symbol = (4 * np.sin(k / 2) ** 2).sum(axis=0)
        for separation in (1, 2):
            source = np.zeros(count)
            source[0] = 1
            source[sites[(separation,) + (0,) * (space_dim - 1)]] = -1
            potential = spsolve(lap[1:, 1:], source[1:])
            direct = source[1:] @ potential / 2
            fourier = np.sum(((1 - np.cos(separation * k[0]))[symbol > 0]) /
                             symbol[symbol > 0]) / count
            assert_allclose(direct, fourier, atol=2e-12, rtol=0)
            if separation == 1:
                assert_allclose(fourier, (1 - 1 / count) / (2 * space_dim), atol=1e-12)
    print("PASS  static coefficient from direct Poisson solves and momentum sums")


if __name__ == "__main__":
    cube_test()
    rarity_constants()
    two_slabs()
    spatial_flow()
    static_potential()
