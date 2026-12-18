"""Independent exact count of candidate invariant spatial coefficients in rot:loops.

A signed permutation reflects each coordinate separately and relabels the axes.
The antisymmetry in the two identical vector legs of v Y dY comes from
integrating by parts and the absence of an invariant Omega Y Y tensor.
"""
from collections import Counter, deque
from itertools import permutations, product

def dimension(rank, constraints=()):
    unseen = set(product(range(3), repeat=rank))
    n = 0
    while unseen:
        x = min(unseen)
        signs = {x: 1}
        todo = deque([x])
        ok = True
        while todo:
            y = todo.popleft()
            if any(v % 2 for v in Counter(y).values()):
                ok = False
            orbit = [(tuple(p[i] for i in y), 1) for p in permutations(range(3))]
            for i, j, sign in constraints:
                z = list(y)
                z[i], z[j] = z[j], z[i]
                orbit.append((tuple(z), sign))
            for z, a in orbit:
                if z not in signs:
                    signs[z] = a * signs[y]
                    todo.append(z)
                elif signs[z] != a * signs[y]:
                    ok = False
        unseen.difference_update(signs)
        n += int(ok)
    return n

if __name__ == '__main__':
    assert [dimension(i) for i in range(6)] == [1, 0, 1, 0, 4, 0]
    assert dimension(2, ((0,1,-1),)) == 0        # Omega times scalar
    assert dimension(4, ((0,1,-1),(2,3,1))) == 0 # Omega Y Y
    assert dimension(4, ((1,2,-1),(2,3,-1))) == 0 # v Y Y Y in alternating color
    assert dimension(4, ((1,3,-1),)) == 1        # v Y dY modulo total derivatives
    assert dimension(2) == 1                     # v grad Z or v grad |H|^2
    print("Signed-axis counts pass. The v Y dY term has rank one after integration by parts.")
