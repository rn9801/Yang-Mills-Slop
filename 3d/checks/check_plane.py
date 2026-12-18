"""Verify the plaquette insertion and transport identities in pure_plane.tex.

Uses deterministic random noncommuting SU(k) links and exact tangent
formulas evaluated in floating point. No spectral or continuum estimate
is inferred from these finite tests.
"""
from __future__ import annotations

from collections.abc import Mapping

import numpy as np


def inv(u):
    return u.conjugate().T


def ad(u, a):
    return u @ a @ inv(u)


def product(matrices):
    return np.linalg.multi_dot(matrices)


def random_group(k, rng):
    z = rng.normal(size=(k, k)) + 1j * rng.normal(size=(k, k))
    q, r = np.linalg.qr(z)
    q *= np.diag(r) / np.abs(np.diag(r))
    q[:, 0] *= np.linalg.det(q).conjugate()
    return q


def generator(k, rng):
    z = rng.normal(size=(k, k)) + 1j * rng.normal(size=(k, k))
    a = z - inv(z)
    a -= np.trace(a) * np.eye(k) / k
    return a / np.linalg.norm(a)


def plaquette_terms(x, y):
    return [(("h", x, y - 1), False), (("v", x, y), False),
            (("h", x, y), True), (("v", x - 1, y), True)]


def plaquette_derivative(links: Mapping, tangents: Mapping, x: int, y: int):
    terms = plaquette_terms(x, y)
    values = [inv(links[e]) if rev else links[e] for e, rev in terms]
    derivative = np.zeros_like(values[0])
    for idx, (e, rev) in enumerate(terms):
        if e in tangents:
            changed = values.copy()
            changed[idx] = inv(tangents[e]) if rev else tangents[e]
            derivative += product(changed)
    return product(values), derivative


def draw_case(k, side, rng):
    links = {}
    for x in range(side + 3):
        for y in range(side + 2):
            if x:
                links["h", x, y] = random_group(k, rng)
            if y:
                links["v", x, y] = random_group(k, rng)
    return links


def frames(links, side):
    k = links["h", 1, 0].shape[0]
    a = {(0, 0): np.eye(k)}
    for y in range(1, side + 2):
        a[0, y] = a[0, y - 1] @ links["v", 0, y]
    for y in range(side + 2):
        for x in range(1, side + 3):
            a[x, y] = a[x - 1, y] @ links["h", x, y]
    return a


def route(links, side, initial, detour):
    """Start at v(2,2) and use each of the two routes across an m-square."""
    tangents = {}
    a = frames(links, side)
    x0 = y0 = 2
    x1 = x0 + side
    top = y0 + side - 1
    b = ad(inv(a[x0, y0 - 1]), initial)
    incoming = ("v", x0, y0)
    tangents[incoming] = b @ links[incoming]
    if not detour:
        for x in range(x0 + 1, x1 + 1):
            b = ad(inv(links["h", x, y0 - 1]), b)
            edge = ("v", x, y0)
            tangents[edge] = b @ links[edge]
    else:
        for y in range(y0, top):
            b = ad(inv(links["v", x0, y]), b)
            edge = ("h", x0 + 1, y)
            tangents[edge] = -b @ links[edge]
        b = ad(inv(links["v", x0, top]), b)
        for x in range(x0 + 1, x1):
            b = ad(inv(links["h", x, top]), b)
            edge = ("v", x, top)
            tangents[edge] = links[edge] @ b
        b = ad(inv(links["h", x1, top]), b)
        for y in range(top, y0, -1):
            b = ad(links["v", x1, y], b)
            edge = ("h", x1, y - 1)
            tangents[edge] = links[edge] @ b
        edge = ("v", x1, y0)
        tangents[edge] = links[edge] @ b

    worst = 0.0
    for x in range(1, x1 + 1):
        for y in range(1, top + 1):
            p, delta = plaquette_derivative(links, tangents, x, y)
            if (x, y) == (x0, y0):
                b0 = ad(inv(a[x0 - 1, y0 - 1]), initial)
                worst = max(worst, np.linalg.norm(delta - b0 @ p))
            else:
                worst = max(worst, abs(np.trace(delta)))
    end = ("v", x1, y0)
    outgoing = ad(a[x1, y0 - 1], tangents[end] @ inv(links[end]))

    def vertical(x, y):
        return a[x, y - 1] @ links["v", x, y] @ inv(a[x, y])

    if detour:
        loop = product([vertical(x1, y) for y in range(y0, top + 1)] +
                       [inv(vertical(x0, y)) for y in range(top, y0 - 1, -1)])
        predicted = ad(loop, initial)
    else:
        predicted = initial
    return max(worst, np.linalg.norm(outgoing - predicted))


def main():
    rng = np.random.default_rng(2329)
    errors = []
    for k in (2, 3, 5):
        for side in (2, 3, 4, 7):
            for _ in range(8):
                links = draw_case(k, side, rng)
                initial = generator(k, rng)
                errors.extend(route(links, side, initial, flag) for flag in (True, False))
    print(f"Checked {len(errors)} route choices. Largest residual {max(errors):.2e}.")
    assert max(errors) < 1e-11


if __name__ == "__main__":
    main()
