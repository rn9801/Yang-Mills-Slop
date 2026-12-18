"""Exact projected frame, broken variation, and radial stationary-value jets.

The coefficients below are Gaussian rationals. This checks selected noncommuting
paths from the classical argument, without making a regularity assumption about
the sum over all lattice fields.
"""
from sympy import I, Matrix, Rational as Rat, binomial, eye, factorial, re, zeros

ORDER = 6


def series(M):
    return [M] + [zeros(*M.shape) for _ in range(ORDER)]


def scale(A, factor):
    return [(a*factor).expand() for a in A]


def add(*args):
    return [sum((a[j] for a in args), zeros(*args[0][j].shape)).expand()
            for j in range(ORDER+1)]


def mul(A, B):
    return [sum((A[k]*B[j-k] for k in range(j+1)),
                zeros(A[0].rows, B[0].cols)).expand()
            for j in range(ORDER+1)]


def adj(A):
    return [a.H for a in A]


def function(X, coefficients):
    """Taylor sum with X[0] equal to zero."""
    assert X[0] == zeros(*X[0].shape)
    unit = series(eye(X[0].rows))
    result, power = scale(unit, coefficients(0)), unit
    for k in range(1, ORDER+1):
        power = mul(power, X)
        result = add(result, scale(power, coefficients(k)))
    return result


def exponential(A):
    return [(A**k/factorial(k)).expand() for k in range(ORDER+1)]


def polar(U):
    q = U[0].rows
    minus_identity = series(-eye(q))
    Gram = add(mul(adj(U), U), minus_identity)
    raw = mul(U, function(Gram, lambda k: binomial(Rat(-1, 2), k)))
    assert mul(adj(raw), raw) == series(eye(q))
    log_raw = function(add(raw, minus_identity),
                       lambda k: 0 if k == 0 else Rat((-1)**(k-1), k))
    determinant_shift = [(-x.trace()/q).expand()*eye(q) for x in log_raw]
    phase = function(determinant_shift, lambda k: 1/factorial(k))
    return mul(raw, phase)


def check(q):
    A, B, C = zeros(q), zeros(q), zeros(q)
    for j in range(1, q-1):
        A[j, j] = I*j
        A[j+1, j] = 1
        A[j, j+1] = -1
        B[j, j+1] = B[j+1, j] = I*(j+1)
        C[1, j+1] = 1+I
        C[j+1, 1] = -1+I
    A[-1, -1] = -A.trace()
    for a in [A, B, C]:
        assert a.H == -a and a.trace() == 0
    assert (A*B-B*A).expand() != zeros(q)
    U, V = mul(exponential(A), exponential(B)), exponential(C)
    frame = polar(add(scale(U, Rat(1,3)), scale(V, Rat(2,3))))
    assert mul(adj(frame), frame) == series(eye(q))
    phase = [u[0, 0] for u in frame]
    assert phase[:3] == [1, 0, 0]
    assert all(re(x) == 0 for x in phase[1:6])
    assert re(phase[6]) == phase[3]**2/2
    assert (phase[3] != 0) == (q >= 4)

    # A coarse residual target and two broken variations of chord squared.
    target = mul(exponential(B), exponential(A))
    relative = mul(target, adj(frame))
    T = -I*eye(q)
    T[0, 0] = I*(q-1)
    S = zeros(q)
    S[1, 0] = 2+I
    S[0, 1] = -2+I
    derivative = [(-re((T*u).trace())).expand() for u in relative]
    assert derivative[:3] == [0, 0, 0]
    assert all(re((S*u).trace()) == 0 for u in relative)
    assert (derivative[3] != 0) == (q >= 4)


    # Two fine complex scalars with positive fine Hessian and one penalty.
    # Minimum of h* K h + |1-P h|^2 equals (1+P K^{-1} P*)^{-1}.
    unit = series(eye(1))
    K = Matrix([[5, -2], [-2, 3]])
    P = [Matrix([[Rat(2,7)*u, Rat(5,7) if j == 0 else 0]])
         for j, u in enumerate(phase)]
    trial = series(Matrix([2, -3]))
    error = add(unit, scale(mul(P, trial), -1))
    value = mul(error, adj(error))
    denominator = add(unit, mul(mul(P, series(K.inv())), adj(P)))
    D0 = denominator[0][0]
    delta = add(scale(denominator, 1/D0), scale(unit, -1))
    stationary = scale(function(delta, lambda k: (-1)**k), 1/D0)
    assert mul(denominator, stationary) == unit
    for term in [value, stationary]:
        assert all(term[j][0] == 0 for j in range(1, 6))
        assert (term[6][0] != 0) == (q >= 4)
    print(f"SU({q})  phase cubic {phase[3]}  chord variation cubic "
          f"{derivative[3]}  stationary sextic {stationary[6][0]}")


if __name__ == "__main__":
    for rank in (3, 4, 5):
        check(rank)
