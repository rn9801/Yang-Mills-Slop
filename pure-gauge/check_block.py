"""Finite checks of the Gaussian block calculation at d = 5 and L = 3.

Run from the repository root with
    OPENBLAS_NUM_THREADS=1 python3 -B pure-gauge/check_block.py

The equation numbers refer to "Two phases of pure SU(N) lattice gauge
theory in dimension greater than four" (pure-gauge/SU-N-phase-transitions.tex,
Sections 3, 5.1, 6.4 and 7).

For one colour and three coarse momenta, compare minimization of the
quadratic form with direct propagation of the Gaussian covariance. Test
both the identity precision and a finite-range perturbation. The Gram
check retains only some of the eight based copies of each plaquette.

These are floating-point checks at selected momenta. They leave open
the uniform bounds in L, the compact change of variables, large-field
estimates and the density iteration in Proposition 7.1.
"""

from functools import lru_cache
from itertools import combinations, permutations, product

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal
from scipy import linalg, sparse
from scipy.integrate import quad


DIMENSION = 5
L = 3
OFFSETS = np.arange(-(L // 2), L // 2 + 1)
MODES = np.array(list(product(OFFSETS, repeat=DIMENSION)))
EDGES = tuple(combinations(range(DIMENSION), 1))
FACES = tuple(combinations(range(DIMENSION), 2))
TOLERANCE = 2e-10
PROBES = 11


def adjoint(matrix):
    return matrix.conjugate().T


def check(name, actual, expected):
    """Assert absolute accuracy and return the largest entrywise error."""
    if not (np.isfinite(actual).all() and np.isfinite(expected).all()):
        raise AssertionError(f"Nonfinite entries in {name}")
    assert_allclose(actual, expected, atol=TOLERANCE, rtol=0, err_msg=name)
    return np.max(np.abs(actual - expected))


def curl_symbol(difference):
    """Exterior multiplication on one-forms by v_j = exp(i k_j) - 1."""
    curl = np.zeros((len(FACES), DIMENSION), dtype=complex)
    for row, (i, j) in enumerate(FACES):
        curl[row, j] = difference[i]
        curl[row, i] = -difference[j]
    return curl


def bump(x):
    return np.exp(-1 / (1 - x**2)) if abs(x) < 1 else 0.0


# In Lemma 3.1 convolve the tent with an even smooth density of radius
# 1/4. The correction bump of radius 1/2 has discrete block average one.
BUMP_MASS = quad(bump, -1, 1, epsabs=1e-13, epsrel=1e-13)[0]
BUMP_AVERAGE = np.mean([bump(2*x/L) for x in OFFSETS])


@lru_cache(None)
def smooth_tent(x):
    """Convolution at x/L. Split the integral at the corners of the tent."""
    u = x / L
    corners = [4*(u - corner) for corner in (-1, 0, 1)]
    integral = quad(
        lambda z: bump(z) * max(0, 1 - abs(u - z/4)),
        -1, 1, points=[z for z in corners if -1 < z < 1],
        epsabs=1e-13, epsrel=1e-13,
    )[0]
    return integral / BUMP_MASS


@lru_cache(None)
def corrected_tent(x):
    """Sample phi_L at x/L. At each grid point just one bump contributes."""
    block = (x + L // 2) // L
    average = np.mean([smooth_tent(block*L + s) for s in OFFSETS])
    correction = float(block == 0) - average
    return smooth_tent(x) + correction * bump(2*(x/L - block)) / BUMP_AVERAGE


def section_factors(momentum, frequencies):
    """Fourier coefficients of the one-dimensional U_0 and U_1 lifts."""
    # The corrected tent is supported on [-3/2, 3/2]. For x in the
    # central block the range below covers its translates at x and x+1.
    shifts = np.arange(-3, 4)
    phase = np.exp(1j * np.outer(shifts, momentum))
    vertex = np.array([[corrected_tent(x - L*j) for j in shifts] for x in OFFSETS])
    forward = np.array([[corrected_tent(x + 1 - L*j) for j in shifts] for x in OFFSETS])
    # theta_L at the midpoint uses the sum of forward differences over
    # shifts strictly larger than the current shift. This works at p=0.
    later_shifts = np.tril(np.ones((len(shifts), len(shifts))), -1)
    edge = L * (forward - vertex) @ later_shifts
    fourier = np.exp(-1j * frequencies[:, :, None] * OFFSETS) / L
    return tuple(
        np.sum(fourier * (values @ phase).T, axis=2) for values in (vertex, edge)
    )


def block_maps(momentum, frequencies):
    """Build Q_k of (3.1) and R_k of Lemma 3.1 in mode-major order."""
    block_mean = np.exp(1j * frequencies[:, :, None] * OFFSETS).mean(axis=2)
    mean = block_mean.prod(axis=1)
    segment = np.exp(1j * frequencies[:, :, None] * np.arange(L)).mean(axis=2)
    vertex, edge = section_factors(momentum, frequencies)

    def maps(cells):
        degree = len(cells[0])
        average = []
        lift = []
        for cell in cells:
            average.append(mean * segment[:, cell].prod(axis=1))
            factors = [edge[:, j] if j in cell else vertex[:, j] for j in range(DIMENSION)]
            lift.append(np.prod(factors, axis=0))
        # Each orientation couples only to the same orientation at the other scale.
        coarse = np.hstack([np.diag(row) for row in np.array(average).T])
        fine = np.vstack([np.diag(row) for row in np.array(lift).T])
        return L**(degree - 2) * coarse, L**(2 - degree) * fine

    return mean, *maps(EDGES), *maps(FACES)


def unit_probes(size, generator):
    shape = (size, PROBES)
    columns = generator.normal(size=shape) + 1j * generator.normal(size=shape)
    return columns / np.linalg.norm(columns, axis=0)


@lru_cache(None)
def based_copy_maps():
    """Check the signed-permutation average on all columns in Section 7.3."""
    # Index a geometric plaquette's eight based copies by the two signed
    # directions and the order in which they are traversed. Reversing one
    # direction or swapping the two directions reverses the orientation.
    copies = list(product((1, -1), repeat=3))
    index = {copy: j for j, copy in enumerate(copies)}
    orientations = np.prod(copies, axis=1)
    embedding = np.kron(np.eye(len(FACES)), orientations[:, None]) / np.sqrt(8)

    # Pull the canonical selector back by every signed permutation of
    # the five axes. Work with copies grouped at their geometric face,
    # so moving the base corner only changes the copy index.
    counts = np.zeros((len(FACES), len(copies)), dtype=int)
    group_size = 0
    for axes in permutations(range(DIMENSION)):
        for signs in product((1, -1), repeat=DIMENSION):
            group_size += 1
            for face, (i, j) in enumerate(FACES):
                order = 1 if axes[i] < axes[j] else -1
                counts[face, index[signs[i], signs[j], order]] += 1
    assert_array_equal(8 * counts, group_size)
    # A single selector rescales its chosen entry by sqrt(8). The
    # average is iota* even on data with only some of the copies present.
    weights = np.sqrt(8) * counts * orientations / group_size
    averaged_selector = linalg.block_diag(*weights)
    check("averaged selector", averaged_selector, adjoint(embedding))
    return embedding, averaged_selector


def check_masked_gram(coarse_precision, response, fluctuations, probes, generator):
    """Test (3.10) and the flat version of (5.6) with masked columns."""
    count = len(FACES)
    # A rectangular B_2 with a positive raw part, as in (7.1) at r=1.
    eigenvalues, vectors = linalg.eigh(coarse_precision)
    raw_weight = 0.1
    if eigenvalues.min() <= raw_weight**2:
        raise AssertionError("Insufficient room for the selected raw weight")
    root = (vectors * np.sqrt(eigenvalues - raw_weight**2)) @ adjoint(vectors)
    factor = np.vstack([raw_weight * np.eye(count), root])
    transfer = response @ linalg.solve(coarse_precision, adjoint(factor), assume_a="pos")

    # Retain between one and seven copies per face. This mask tests
    # columns outside the image of iota. Apply the average on the left
    # and compute the predicted Gram matrix independently using iota.
    embedding, selector = based_copy_maps()
    mask = np.concatenate([generator.permutation(8) <= j % 7 for j in range(count)])
    retained = embedding[mask]
    outputs = np.hstack([fluctuations, transfer @ factor @ selector[:, mask]])
    target = linalg.block_diag(
        adjoint(probes) @ probes, retained @ coarse_precision @ adjoint(retained)
    )
    return check("partly masked Gram matrix", adjoint(outputs) @ outputs, target)


def check_momentum(momentum, generator):
    """Compare the two constructions at a single real block momentum."""
    frequencies = (momentum + 2*np.pi*MODES) / L
    differences = np.expm1(1j * frequencies)
    coarse_curl = curl_symbol(np.expm1(1j * momentum))
    symbols = [curl_symbol(v) for v in differences]
    curl = sparse.block_diag(symbols, format="csr")
    gradient = sparse.block_diag([v[:, None] for v in differences], format="csr")
    mean, q1, r1, q2, r2 = block_maps(momentum, frequencies)
    errors = [
        check("Q1 R1", q1 @ r1, np.eye(DIMENSION)),
        check("Q2 R2", q2 @ r2, np.eye(len(FACES))),
        check("d Q1 = Q2 d", coarse_curl @ q1, q2 @ curl),
        check("d R1 = R2 d", curl @ r1, r2 @ coarse_curl),
    ]

    # Keep the harmonic two-forms at frequency zero. Away from zero
    # the space of closed two-forms is the image of the curl.
    zero_mode = np.all(momentum == 0)
    closed = np.eye(len(FACES)) if zero_mode else linalg.orth(coarse_curl)
    laplacian = np.sum(abs(differences)**2, axis=1)
    projectors = [
        symbol @ adjoint(symbol) / value if value else np.eye(len(FACES))
        for symbol, value in zip(symbols, laplacian)
    ]
    gauge = (np.eye(len(MODES)) - np.outer(mean.conj(), mean)) @ adjoint(gradient)
    flux_probes = unit_probes(curl.shape[0], generator)
    link_probes = unit_probes(curl.shape[1], generator)

    for strength in (0.0, 0.052):
        # M(k) = (1 + strength * |v(k)|^2) I. The first pass supplies
        # the identity-precision reference for the variation formula (3.9).
        weights = 1 + strength * laplacian
        precision = np.repeat(weights, len(FACES))[:, None]
        hessian = (adjoint(curl) @ sparse.diags(precision[:, 0]) @ curl).toarray()
        hessian += adjoint(q1) @ q1 + adjoint(gauge) @ gauge
        upper = linalg.cholesky(hessian)
        # Minimize (3.5) using the gauge-fixed version of (3.6).
        shift = linalg.cho_solve((upper, False), -adjoint(curl) @ (precision * r2))
        curvature = r2 + curl @ shift
        noise = q1 @ shift
        stationarity = adjoint(curl) @ (precision * curvature) + adjoint(q1) @ noise
        errors.append(check("stationarity", stationarity, 0))
        errors.append(check("gauge condition", gauge @ shift, 0))
        coarse_precision = (
            adjoint(curvature) @ (precision * curvature) + adjoint(noise) @ noise
        )
        if zero_mode:
            errors.append(
                check("zero mode normalization", coarse_precision, np.eye(len(FACES)))
            )
        if strength == 0:
            reference_precision, reference_curvature = coarse_precision, curvature
        else:
            variation = adjoint(curvature) @ ((precision - 1) * reference_curvature)
            errors.append(
                check("variation", coarse_precision - reference_precision, variation)
            )

        # Direct propagation under Q2 f + d e, with independent unit
        # noise e. Compare with the inverse *on* closed cochains.
        covariance = sparse.block_diag(
            [projector / weight for projector, weight in zip(projectors, weights)],
            format="csr",
        )
        image = q2 @ covariance @ adjoint(q2) + coarse_curl @ adjoint(coarse_curl)
        restricted = adjoint(closed) @ coarse_precision @ closed
        inverse = closed @ linalg.solve(restricted, adjoint(closed), assume_a="pos")
        errors.append(check("Gaussian image", image, inverse))

        # Probe (3.12) without forming the dense fine covariance matrix.
        conditional = curl @ linalg.cho_solve((upper, False), adjoint(curl) @ flux_probes)
        correction = curvature @ inverse @ (adjoint(curvature) @ flux_probes)
        errors.append(
            check("conditional covariance", conditional, covariance @ flux_probes - correction)
        )

        # The inverse upper Cholesky factor whitens H just as H^(-1/2)
        # does. The two choices differ only by a unitary change of basis.
        whitened = linalg.solve_triangular(upper, link_probes)
        fluctuations = np.vstack([
            np.sqrt(precision) * (curl @ whitened), q1 @ whitened, gauge @ whitened
        ])
        response = np.vstack([
            np.sqrt(precision) * curvature, noise, np.zeros((len(MODES), len(FACES)))
        ])
        errors.append(
            check_masked_gram(coarse_precision, response, fluctuations, link_probes, generator)
        )
    return max(errors)


def main():
    generator = np.random.default_rng(839)
    print(f"Gaussian block check, d={DIMENSION}, L={L}, one colour, {PROBES} probes")
    momenta = {
        "zero": np.zeros(DIMENSION),
        "interior": np.array([0.5, 0.9, -1.21, 0.4, -0.13]),
        "boundary": np.array([np.pi, -np.pi, np.pi, 0, 0]),
    }
    for name, momentum in momenta.items():
        residual = check_momentum(momentum, generator)
        print(f"{name:>8}    maximum absolute residual {residual:.3e}")
    print("PASS  Finite Gaussian block identities and partially masked Gram matrices")


if __name__ == "__main__":
    main()
