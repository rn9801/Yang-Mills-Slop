"""Exact planar large-N Wilson loops for rational polygons.

A loop may intersect or retrace itself. Vertices are closed cyclically.
Face labels begin at one. Negative letters mean inverse transports.
An expression is {rate: (c0, c1, ...)} for the sum of
exp(-rate * alpha) * (c0 + c1*alpha + ...).

No numerical quadrature or Monte Carlo is used for the face calculation.
The number of subwords can grow rapidly for complicated polygons.
"""
from __future__ import annotations

import argparse
import json
from collections import defaultdict, deque
from dataclasses import dataclass
from decimal import (
    Decimal, Overflow, ROUND_CEILING, ROUND_FLOOR, ROUND_HALF_EVEN,
    Underflow, localcontext,
)
from fractions import Fraction
from functools import cmp_to_key, lru_cache
from typing import Iterable, Sequence

Q = Fraction
Point = tuple[Q, Q]
Edge = tuple[Point, Point]
Word = tuple[int, ...]
Expression = dict[Q, tuple[Q, ...]]


def rational(x) -> Q:
    return Q(str(x)) if isinstance(x, float) else Q(x)


def reverse(word: Word) -> Word:
    return tuple(-i for i in reversed(word))


def reduce_word(word: Iterable[int]) -> Word:
    """Free and cyclic reduction valid inside one trace."""
    stack: list[int] = []
    for x in word:
        if stack and stack[-1] == -x:
            stack.pop()
        else:
            stack.append(x)
    left, right = 0, len(stack)
    while left + 1 < right and stack[left] == -stack[right - 1]:
        left += 1
        right -= 1
    return tuple(stack[left:right])


def canonical(word: Word) -> Word:
    """Cyclic order and reversal give the same real master value."""
    word = reduce_word(word)
    if not word:
        return ()
    if len(set(word)) == 1:
        return (-abs(word[0]),) * len(word)
    return min(v[i:] + v[:i] for v in (word, reverse(word))
               for i in range(len(v)))


def _add_polynomial(out, rate: Q, poly: Sequence[Q], scale: Q = Q(1)):
    coeff = out.setdefault(rate, [])
    coeff.extend([Q(0)] * (len(poly) - len(coeff)))
    for i, c in enumerate(poly):
        coeff[i] += scale * c


def _add_product(out, left: Expression, right: Expression, scale: Q):
    for a, u in left.items():
        for b, v in right.items():
            poly = [Q(0)] * (len(u) + len(v) - 1)
            for i, x in enumerate(u):
                for j, y in enumerate(v):
                    poly[i + j] += x * y
            _add_polynomial(out, a + b, poly, scale)


def _solve(rate: Q, source) -> Expression:
    """Solve F' + rate F = source, F(0) = 1, by exact coefficients."""
    result: dict[Q, list[Q]] = {}
    constant = Q(1)
    for beta, p in source.items():
        if beta == rate:
            q = [Q(0)] + [c / (i + 1) for i, c in enumerate(p)]
        else:
            q = [Q(0)] * (1 + len(p))
            for i in reversed(range(len(p))):
                q[i] = (p[i] - (i + 1) * q[i + 1]) / (rate - beta)
            q.pop()
        constant -= q[0]
        _add_polynomial(result, beta, q)
    _add_polynomial(result, rate, [constant])
    for p in result.values():
        while p and not p[-1]:
            p.pop()
    return {b: tuple(p) for b, p in sorted(result.items()) if p}


def word_formula(word: Iterable[int], areas: Sequence) -> Expression:
    """Evaluate a trace of a lasso word, with times alpha * areas[i-1]."""
    areas = tuple(rational(a) for a in areas)
    word = tuple(word)
    if any(a < 0 for a in areas):
        raise ValueError("face areas must be nonnegative")
    if any(type(i) is not int or not 1 <= abs(i) <= len(areas) for i in word):
        raise ValueError("letters must be signed integers indexing the face areas")

    # A face of zero area has identity transport.
    word = tuple(i for i in word if areas[abs(i)-1])

    @lru_cache(maxsize=None)
    def evaluate(w: Word) -> Expression:
        if not w:
            return {Q(0): (Q(1),)}
        # The single-face Laguerre formula avoids a long chain of cuts.
        if len(set(w)) == 1:
            n = len(w)
            time = n * areas[abs(w[0])-1]
            coeff = [Q(1)]
            for k in range(1, n):
                coeff.append(-coeff[-1] * time * (n-k) / (k*(k+1)))
            return {time/2: tuple(coeff)}
        source = {}
        rate = sum((areas[abs(x) - 1] for x in w), Q(0)) / 2
        # Mark the left of a positive letter and the right of its inverse.
        # In a cyclically reduced word equal-face marks cannot coincide.
        slots = defaultdict(list)
        for j, letter in enumerate(w):
            slots[abs(letter)].append(((j + (letter < 0)) % len(w),
                                       1 if letter > 0 else -1))
        for face, marks in slots.items():
            for i, (a, sign_a) in enumerate(marks):
                for b, sign_b in marks[i + 1:]:
                    lo, hi = sorted((a, b))
                    assert lo < hi
                    left = evaluate(canonical(w[lo:hi]))
                    right = evaluate(canonical(w[hi:] + w[:lo]))
                    _add_product(source, left, right,
                                 -sign_a * sign_b * areas[face - 1])
        return _solve(rate, source)

    return evaluate(canonical(word))


def _minus(p: Point, q: Point) -> Point:
    return p[0] - q[0], p[1] - q[1]


def _cross(u: Point, v: Point) -> Q:
    return u[0] * v[1] - u[1] * v[0]


def _parameter(x: Point, p: Point, u: Point) -> Q:
    axis = 0 if u[0] else 1
    return (x[axis] - p[axis]) / u[axis]


def _subdivide(vertices: Sequence[Point]) -> list[Edge]:
    edges = [(p, q) for p, q in zip(vertices, vertices[1:] + vertices[:1])
             if p != q]
    cuts = [{p, q} for p, q in edges]
    for i, (p, q) in enumerate(edges):
        u = _minus(q, p)
        for j, (r, s) in enumerate(edges[:i]):
            v = _minus(s, r)
            det = _cross(u, v)
            diff = _minus(r, p)
            if det:
                t = _cross(diff, v) / det
                h = _cross(diff, u) / det
                if 0 <= t <= 1 and 0 <= h <= 1:
                    x = (p[0] + t * u[0], p[1] + t * u[1])
                    cuts[i].add(x)
                    cuts[j].add(x)
            elif not _cross(diff, u):
                for x in (p, q):
                    if 0 <= _parameter(x, r, v) <= 1:
                        cuts[j].add(x)
                for x in (r, s):
                    if 0 <= _parameter(x, p, u) <= 1:
                        cuts[i].add(x)
    walk = []
    for (p, q), points in zip(edges, cuts):
        u = _minus(q, p)
        ordered = sorted(points, key=lambda x: _parameter(x, p, u))
        walk.extend(zip(ordered, ordered[1:]))
    return walk


def _angle_compare(u: Point, v: Point) -> int:
    """Compare rays counterclockwise starting at the positive horizontal."""
    a = u[1] < 0 or (u[1] == 0 and u[0] < 0)
    b = v[1] < 0 or (v[1] == 0 and v[0] < 0)
    if a != b:
        return 1 if a else -1
    det = _cross(u, v)
    return -1 if det > 0 else (1 if det < 0 else 0)


def _faces(walk):
    neighbors = defaultdict(set)
    for p, q in walk:
        neighbors[p].add(q)
        neighbors[q].add(p)
    successor = {}
    for p, adjacent in neighbors.items():
        # Following the previous ray at a vertex keeps the face on the left.
        rays = sorted(adjacent, key=cmp_to_key(
            lambda u, v: _angle_compare(_minus(u, p), _minus(v, p))))
        for j, q in enumerate(rays):
            successor[q, p] = (p, rays[j - 1])
    boundary, signed_areas, face_of = [], [], {}
    for start in sorted(successor):
        if start in face_of:
            continue
        cycle = []
        edge = start
        while edge not in face_of:
            face_of[edge] = len(boundary)
            cycle.append(edge)
            edge = successor[edge]
        assert edge == start
        boundary.append(cycle)
        signed_areas.append(sum((_cross(x, y) for x, y in cycle), Q(0)) / 2)
    return boundary, signed_areas, face_of


@dataclass(frozen=True)
class Lasso:
    areas: tuple[Q, ...]
    word: Word

    def formula(self) -> Expression:
        return word_formula(self.word, self.areas)


def polygon_lasso(vertices: Iterable[Sequence]) -> Lasso:
    """Planarize a closed walk, then solve for the dual-tree edges."""
    points = [(rational(x), rational(y)) for x, y in vertices]
    if not points:
        raise ValueError("at least one vertex is required")
    walk = _subdivide(points)
    if not walk:
        return Lasso((), ())
    boundary, area, face_of = _faces(walk)
    exterior = min(range(len(area)), key=area.__getitem__)
    assert sum(area) == 0
    if len(area) == 1:
        return Lasso((), ())

    # Build a dual spanning tree from the exterior. Its complement is
    # the gauge-fixed primal tree. Store the parent edge with child on left.
    number = {exterior: 0}
    parent_edge = {}
    queue = deque([exterior])
    while queue:
        f = queue.popleft()
        for p, q in boundary[f]:
            g = face_of[q, p]
            if g not in number:
                number[g] = len(number)
                parent_edge[g] = (q, p)
                queue.append(g)
    assert len(number) == len(area)
    bounded = list(number)[1:]
    assert all(area[g] > 0 for g in bounded)

    # Start each counterclockwise face at its parent edge. Then
    # face_letter = edge_transport * product_of_other_edges.
    forms = {}
    for g in reversed(bounded):
        e = parent_edge[g]
        turn = boundary[g]
        pos = turn.index(e)
        rest = turn[pos + 1:] + turn[:pos]
        tail = tuple(x for f in rest for x in forms.get(f, ()))
        forms[e] = (number[g],) + reverse(tail)
        forms[e[::-1]] = reverse(forms[e])
    word = reduce_word(x for edge in walk for x in forms.get(edge, ()))
    return Lasso(tuple(area[g] for g in bounded), word)


def value(expr: Expression, alpha, digits: int = 28) -> Decimal:
    """Round to significant decimal digits, checking both interval ends.

    Horner evaluation at rational alpha is exact. The decimal exponential
    is correctly rounded to nearest, so its two adjacent numbers enclose
    the true value. Increase working precision until both bounds round to
    the same answer. Raise ArithmeticError if the precision budget or
    decimal exponent range is exhausted.
    """
    x = rational(alpha)
    if digits < 1:
        raise ValueError("digits must be positive")
    if x < 0:
        raise ValueError("alpha must be nonnegative")

    terms = {}
    for rate, poly in expr.items():
        coefficient = Q(0)
        for c in reversed(poly):
            coefficient = coefficient*x + rational(c)
        exponent = -x*rational(rate)
        terms[exponent] = terms.get(exponent, Q(0)) + coefficient
    terms = {t: c for t, c in terms.items() if c}
    if not terms:
        return Decimal(0)

    def bound(precision, lower):
        with localcontext() as work:
            work.prec = precision
            total = Decimal(0)
            direction = ROUND_FLOOR if lower else ROUND_CEILING
            for t, c in terms.items():
                # A negative coefficient reverses the required inequality.
                below = lower == (c > 0)
                work.rounding = ROUND_FLOOR if below else ROUND_CEILING
                e = (Decimal(t.numerator) / t.denominator).exp()
                e = e.next_minus() if below else e.next_plus()
                work.rounding = direction
                total += e * c.numerator / c.denominator
            return total

    with localcontext() as ctx:
        ctx.prec = digits
        ctx.rounding = ROUND_HALF_EVEN
        ctx.traps[Overflow] = ctx.traps[Underflow] = True
        if len(terms) == 1 and 0 in terms:
            c = terms[0]
            return Decimal(c.numerator) / c.denominator
        precision = digits + 12
        for _ in range(10):
            lo = +bound(precision, True)
            hi = +bound(precision, False)
            if lo == hi:
                return lo
            precision *= 2
        raise ArithmeticError("unable to certify rounding at the requested precision")


def format_formula(expr: Expression) -> str:
    terms = []
    for rate, coeff in expr.items():
        parts = []
        for j, c in enumerate(coeff):
            if not c:
                continue
            factor = "" if j and abs(c) == 1 else str(abs(c))
            if j:
                factor += ("*" if factor else "") + "alpha"
                if j > 1:
                    factor += f"^{j}"
            sign = (" - " if parts else "-") if c < 0 else (" + " if parts else "")
            parts.append(sign + factor)
        polynomial = "".join(parts) or "0"
        if rate:
            exponent = "alpha" if rate == 1 else f"{rate}*alpha"
            if len(parts) > 1:
                polynomial = f"({polynomial})"
            multiplier = "" if polynomial == "1" else (
                "-" if polynomial == "-1" else polynomial + "*")
            terms.append(f"{multiplier}exp(-{exponent})")
        else:
            terms.append(polynomial)
    return " + ".join(terms).replace(" + -", " - ") or "0"


def main() -> None:
    cli = argparse.ArgumentParser(description=__doc__)
    group = cli.add_mutually_exclusive_group(required=True)
    group.add_argument("--polygon", help="JSON list of vertices. The loop closes automatically.")
    group.add_argument("--word", help="JSON list of nonzero signed face numbers.")
    cli.add_argument("--areas", help="JSON list of face areas for --word.")
    cli.add_argument("--alpha", help="Also evaluate at this coupling.")
    cli.add_argument("--digits", default=18, type=int, help="Decimal precision.")
    args = cli.parse_args()

    def parse(text):
        return json.loads(text, parse_float=Decimal)

    try:
        if args.polygon is not None:
            if args.areas is not None:
                cli.error("--polygon computes its own face areas")
            lasso = polygon_lasso(parse(args.polygon))
        else:
            if args.areas is None:
                cli.error("--word requires --areas")
            lasso = Lasso(tuple(rational(a) for a in parse(args.areas)),
                          tuple(parse(args.word)))
        expr = lasso.formula()
        print("Face areas =", "[" + ", ".join(map(str, lasso.areas)) + "]")
        print("Word =", list(lasso.word))
        print("Phi(alpha) =", format_formula(expr))
        if args.alpha is not None:
            print(f"Phi({args.alpha}) =", value(expr, args.alpha, args.digits))
    except (TypeError, ValueError, ArithmeticError, RecursionError) as err:
        cli.error(str(err))


if __name__ == "__main__":
    main()
