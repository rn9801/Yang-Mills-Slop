"""Finite tests of the product comparison in the shear calculation.

This uses exact rational arithmetic throughout. The transfer example is
a two-state chain, not the Wilson integral. The exponent comparisons
assume the error rates of the manuscript as inputs.
"""
from fractions import Fraction as F
from itertools import product
from math import prod


def multiply(a, b):
    """Square-zero variables represented by disjoint bits in a mask."""
    result = {}
    for i, x in a.items():
        for j, y in b.items():
            if not i & j:
                result[i | j] = result.get(i | j, 0) + x*y
    return result


def marks(i, xs):
    result = {0: 1}
    for j, x in enumerate(xs):
        result = multiply(result, {0: 1, 1 << (4*i+j): x})
    return result


def evaluate(poly, u, n):
    letter = {0: 1, 3: u, 12: -u}
    return sum(x * prod(letter.get((k >> (4*i)) & 15, 0) for i in range(n))
               for k, x in poly.items())


def test_marks():
    y = F(1, 4)
    w = y**10
    values = [(-y**-6, F(1, 5)), (F(17, 11), y**-4)]
    new = [(F(3, 5), y**-5), (12, F(-31, 7))]
    for sign in (-1, 1):
        u = sign*y**28
        before, after = {0: 1}, {0: 1}
        for i, (a, b) in enumerate(zip(values, new)):
            before = multiply(before, marks(i, a+b))
            after = multiply(after, marks(i, b+b))
        assert evaluate(before, u, 2) == prod(1+u*(prod(a)-prod(b))
                                             for a, b in zip(values, new))
        assert evaluate(after, u, 2) == 1
        # An error monomial can touch either tile or both. Only the
        # touched tiles use the upper bound for the four marked factors.
        for mask in range(1 << 8):
            penalty = sum(bool(mask & (15 << offset)) for offset in (0, 4))
            value = evaluate(multiply(after, {mask: 1}), u, 2)
            assert abs(value) <= (2**penalty)*w**mask.bit_count()
    print("PASS  Exact tile cancellation, both signs, all two-tile monomials")


def test_reflections():
    # Sixteen binary sites on a circle, eight tiles, four double tiles.
    n = 8
    bond = ((5, 1), (1, 2))  # Positive definite and entrywise positive.
    tile = ((F(4, 5), F(10, 9)), (F(11, 10), F(9, 8)))
    for offset in (0, 1):
        totals = [F(0)]*5
        for bits in product((0, 1), repeat=2*n):
            base = prod(bond[x][bits[i-1]] for i, x in enumerate(bits))
            tilted = base*prod(tile[bits[2*i+(i % 2)]][bits[2*i+1-(i % 2)]]
                               for i in range(n))
            # Three-site event crosses an interior seam. Reverse the test
            # on every second double tile, including at the periodic seam.
            events = []
            for j in range(n//2):
                block = tuple(bits[(2*offset+4*j+k) % (2*n)] for k in range(4))
                if j % 2:
                    block = block[::-1]
                events.append(block[:3] == (1, 1, 0))
            for i, v in enumerate((base, tilted, tilted*events[0],
                                   tilted*all(events), base*all(events))):
                totals[i] += v
        z, zf, first, every, pure = totals
        count = n//2
        ratio = F(9, 8)/F(4, 5)
        assert 0 < (first/zf)**count <= every/zf <= ratio**n*pure/z
    print("PASS  Reflected positive tilts for both double-tile offsets in a chain")


def test_powers():
    tau = F(1, 10**5)
    # Exponents in the pressure comparison after division by the tilt.
    errors = (45-6-28, 40-6-28, 75-28, 28-2*(12+F(1, 5)))
    assert min(errors) > 1 > 6*tau
    assert 50-3 > 40 and 60-3 > 40
    assert 28 > 2*10 and 10 > 6+F(1, 10)
    assert -2*300+(2000/tau+1)*tau/2 > 40+20
    # Last real tilt x^(1/100), block side x^(-1/20).
    last = (F(1, 40)-tau/5, F(1, 20)-F(1, 100)-3*tau,
            F(1, 100)-14*tau, 1-F(5, 20)-F(17, 2)*tau,
            F(3, 80)-tau/50)
    assert min(last) > 6*tau
    print("PASS  Exponent margins for the adjacent and final comparisons")


if __name__ == "__main__":
    test_marks()
    test_powers()
    test_reflections()
