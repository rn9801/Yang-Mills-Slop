"""Independent checks of the scalar/current tree response and signs.

Use r=1 in the dimensionless continuum variables and 8 lambda=1 for the
sampled radial probe. Compare continuum radial quadrature, exact compact
lattice amputation, and a discretized smooth continuum scalar probe.
These are tests of classical coefficients only.
"""
import numpy as np
from numpy.polynomial.legendre import leggauss

DIST = 1.5
RADIUS = 0.70
FRAD = 0.65
ALPHA = 3.0
SIDE = 12.0


def bump(sq, radius, kind=0):
    """Return bump, its coordinate gradient factor, or (-laplacian+1)bump."""
    gap = radius**2 - sq
    safe = np.where(gap > 0, gap, 1)
    val = np.where(gap > 0, np.exp(-ALPHA*sq/safe), 0.)
    b = ALPHA*radius**2
    if kind == 1:
        return -2*b*val/safe**2
    if kind == 2:
        return val*(1+6*b/safe**2+8*b*sq/safe**3-4*b*b*sq/safe**4)
    return val


def yukawa(t, alpha):
    return np.exp(-t/np.sqrt(alpha))/(4*np.pi*alpha*t)


def radial_gradient(t, alpha):
    return -(1/np.sqrt(alpha)+1/t)*yukawa(t, alpha)/t


def reference(n=100, rank=2):
    alpha = rank/(2*(rank-1))
    mass = 1/np.sqrt(alpha)
    c, w = leggauss(n)
    t = (c+1)*RADIUS/2
    q = 4*np.pi*RADIUS/2*np.sum(w*t*np.sinh(mass*t)*bump(t*t, RADIUS)/mass)
    jj = q*q*(mass**2*yukawa(2*DIST, alpha)-radial_gradient(2*DIST, alpha))
    t = (c[:, None]+1)*FRAD/2
    mu = c[None, :]
    factors = t*t*bump(t*t, FRAD)
    l1 = np.sqrt(t*t+DIST**2-2*DIST*t*mu)
    l2 = np.sqrt(t*t+DIST**2+2*DIST*t*mu)
    # Angular average of B.C around the first axis.
    dot = q*q*radial_gradient(l1, alpha)*radial_gradient(l2, alpha)*(DIST**2-t*t*(1+mu*mu)/2)
    assert np.all(dot>0)
    ojj = -4*2*np.pi*(FRAD/2)*np.sum(w[:, None]*w[None, :]*factors*dot)
    return np.array([jj, ojj])


def compute(n, rank=2):
    alpha = rank/(2*(rank-1))
    a = SIDE/n
    x = a*(np.arange(n)-n//2)
    grid = [x[:, None, None], x[None, :, None], x[None, None, :]]
    wave = np.expm1(2j*np.pi*np.fft.fftfreq(n))/a
    q = [wave[:, None, None], wave[None, :, None], wave[None, None, :]]
    laplace = sum(np.abs(j)**2 for j in q)
    denom = 1 + alpha*laplace
    def solve(b):
        B = [np.fft.fftn(b[0]), 0, np.fft.fftn(b[1])]
        div = sum(np.conjugate(j)*F for j, F in zip(q, B))
        return [np.fft.ifftn((F+alpha*j*div)/denom).real for j,F in zip(q,B)]
    def test(sign):
        result = []
        for i in (0,2):
            X = [t+(a/2 if j==i else 0)-(sign*DIST if j==0 else 0)
                 for j,t in enumerate(grid)]
            rad = sum(v*v for v in X)
            result.append(sign*bump(rad, RADIUS, 1)*(-X[2] if i==0 else X[0]))
        return result
    b = test(1)
    c = test(-1)
    B, C = solve(b), solve(c)
    jj = a**3*sum(np.sum(b[k]*C[2*k]) for k in (0,1))
    sq = sum(t**2 for t in grid)
    f = bump(sq, FRAD)
    z = bump(sq, FRAD, 2)
    u = np.fft.ifftn(2*np.fft.fftn(z)/(1+laplace)).real
    def cubic(U):
        source = bulk = 0.
        for i in range(3):
            avg = U+np.roll(U, -1, axis=i)
            if i != 1:
                source += np.sum(avg*(b[i//2]*C[i]+c[i//2]*B[i]))
            bulk -= np.sum(avg*B[i]*C[i])
        return a**3*np.array([source, bulk])
    exact = cubic(2*f)  # z=(-laplacian_a+1)f
    sampled = cubic(u)  # z sampled from the smooth continuum probe
    assert exact[0] == 0
    return np.array([jj, exact[1], sampled[0], sampled[1]])


if __name__ == "__main__":
    target = reference(150)
    np.testing.assert_allclose(target, reference(80), rtol=1.e-9)
    print("continuum radial reference  JJ, OJJ", target, flush=True)
    print("mesh count, JJ, exactly amputated OJJ, sampled-source part, sampled-bulk part")
    for n in (48, 96, 144, 192):
        result = compute(n)
        print(n, result, flush=True)
    np.testing.assert_allclose(result[:2], target, rtol=0.04)
    np.testing.assert_allclose(result[2:].sum(), target[1], rtol=0.04)
    assert abs(result[2]) < 0.01*abs(result[3])
    print("PASS  Coefficients, signs, and elimination of the current-source cubics")
