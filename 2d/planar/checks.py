"""Finite-matrix consistency checks for the normalization in the manuscript.

Run with Python 3, NumPy and SciPy. These checks catch algebraic errors and
do not establish estimates uniform in the lattice spacing or infinite volume.
"""
import math
import numpy as np
from numpy.testing import assert_allclose
from scipy.linalg import expm
from scipy.fft import dctn

rng = np.random.default_rng(5479021)


def basis(n):
    out = []
    for i in range(n):
        for j in range(i):
            x = np.zeros((n, n), complex)
            x[i, j] = 1
            out.extend([x - x.T, 1j * (x + x.T)])
    for k in range(1, n):
        out.append(1j * np.diag([1] * k + [-k] + [0] * (n-k-1))
                   * math.sqrt(2 / (k * (k+1))))
    return np.array(out)


def color_checks():
    for n in (2, 3, 4, 5):
        b = basis(n)
        assert_allclose(-0.5 * np.einsum("aij,bji->ab", b, b).real,
                        np.eye(n*n-1), atol=1e-13)
        assert_allclose(-sum(x @ x for x in b),
                        2*(n*n-1)/n * np.eye(n), atol=1e-13)
    print("PASS  Lie algebra metric and Casimir for SU(2),...,SU(5)")


def curl_matrix(n):
    # H(p,q), p=0..n-1, q=0..n. V(p,q), p=0..n, q=0..n-1.
    # Only interior links are included.
    edges = [(p, q, 0) for p in range(n) for q in range(1, n)]
    edges += [(p, q, 1) for p in range(1, n) for q in range(n)]
    pos = {edge: i for i, edge in enumerate(edges)}
    d = np.zeros((n*n, len(edges)))
    for p in range(n):
        for q in range(n):
            for x, y, j, sign in ((p, q, 0, 1), (p+1, q, 1, 1),
                                  (p, q+1, 0, -1), (p, q, 1, -1)):
                if (x, y, j) in pos:
                    d[p*n+q, pos[x, y, j]] = sign*n
    return d, edges


def reference(n, xi):
    d, edges = curl_matrix(n)
    hodge = d.T @ np.linalg.pinv(d @ d.T, hermitian=True)
    field = hodge @ xi.reshape(-1)
    assert_allclose(d @ field, (xi - np.mean(xi)).ravel(), atol=2e-11)
    k = np.arange(n)
    w = (2*n * np.sin(np.pi*k/(2*n)))**2
    ev = w[:, None] + w[None, :]
    assert_allclose(np.linalg.eigvalsh(d @ d.T),
                    sorted(ev.ravel()), atol=2e-11)
    q = np.sum(1/ev.ravel()[1:])
    assert_allclose(np.sum(hodge*hodge), q, atol=1e-12)
    coeff = dctn(xi, norm='ortho') / n
    assert_allclose(np.sum(field**2)/n**2, np.sum(
        (coeff.ravel()[1:]**2)/ev.ravel()[1:]), atol=1e-11)
    return dict(zip(edges, field))


def grid_checks():
    for n in (1, 2, 4, 8):
        fine = rng.normal(size=(2*n, 2*n)) * (2*n)
        coarse = fine.reshape(n, 2, n, 2).mean(axis=(1, 3))
        tc, tf = reference(n, coarse), reference(2*n, fine)
        h = 1/n
        # Interpolate all links including zero boundary.
        it = {}
        for x in range(2*n):
            for y in range(2*n+1):
                for j in (0, 1):
                    def get(u):
                        edge = (x//2, u, j) if j == 0 else (u, x//2, j)
                        return tc.get(edge, 0.)
                    edge = (x, y, j) if j == 0 else (y, x, j)
                    it[edge] = (get(y//2) + get((y+1)//2))/2
        # Start at bottom midpoint, circulate counterclockwise.
        for p in range(n):
            for q in range(n):
                x, y = 2*p, 2*q
                vals = fine[x:x+2, y:y+2] - coarse[p,q]
                ds = (h/2)**2 * np.array([vals[1,0],vals[1,1],vals[0,1],vals[0,0]])
                s = ds.cumsum()
                it[x+1,y+1,0] -= s[0]/(h/2)
                it[x+1,y+1,1] -= s[1]/(h/2)
                it[x,y+1,0] += s[2]/(h/2)
        diff = {k: (v-tf.get(k,0))*h/2 for k,v in it.items()}
        f = np.zeros((2*n+1, 2*n+1))
        for x in range(2*n+1):
            for y in range(2*n):
                f[x, y+1] = f[x, y] + diff[x,y,1]
        assert_allclose(f[:, -1], 0., atol=1e-12)
        for x in range(2*n):
            for y in range(2*n+1):
                assert_allclose(f[x+1,y]-f[x,y], diff[x,y,0], atol=1e-12)
    print("PASS  Neumann spectrum, flux, counterterm and refinement gradient")


def determinant_checks(n):
    # Work in complex variables, so real trace and log det are twice these.
    nc = 3
    a, m = 1/n, 1.7
    d = nc*n*n
    b = basis(nc)
    def make(g):
        return np.einsum("...a,aij->...ij", g, b)
    x = make(rng.normal(size=(n,n,2,nc*nc-1)))
    f = make(rng.normal(size=(n,n,nc*nc-1)))
    grad = np.stack([(np.roll(f,-1,j)-f)/a for j in range(2)], axis=2)
    I = np.eye(nc)
    def ops(A, t):
        h = np.eye(d, dtype=complex)*(m*m+4/a**2)
        l = np.zeros_like(h)
        w = np.zeros_like(h)
        for p in range(n):
            for q in range(n):
                for j in range(2):
                    i0=(n*p+q)*nc
                    i1=(n*((p+(j==0))%n)+(q+(j==1))%n)*nc
                    r,s=slice(i0,i0+nc),slice(i1,i1+nc)
                    v=A[p,q,j]
                    for mat, entry in ((h,-expm(a*t*v)/a**2),
                                       (l,-v/a), (w,-v@v/2)):
                        mat[r,s] += entry
                        mat[s,r] += entry.conj().T
        return h,l,w
    h0 = ops(x,0)[0]
    c = np.linalg.inv(h0)
    def qform(A):
        _, l, w = ops(A,0)
        return (np.trace(c@w)-0.5*np.trace(c@l@c@l)).real
    assert_allclose(qform(grad),0.,atol=1e-10)
    assert_allclose(qform(x+grad),qform(x),atol=1e-10)
    assert qform(x) > 0
    t = 0.002
    logdet = lambda y: np.linalg.slogdet(y)[1]
    approx = (logdet(ops(x,t)[0])+logdet(ops(x,-t)[0])-2*logdet(h0))/(2*t*t)
    assert_allclose(approx,qform(x),rtol=1e-5)
    # Exact determinant decomposition including link Taylor residual.
    h,l,w = ops(x,1)
    B1 = c@l
    B2 = c@(h-h0-l)
    B = B1+B2
    exact = logdet(h0)-logdet(h)
    r = np.trace(B-B@B/2)-logdet(np.eye(d)+B)
    cross = np.trace(B1@B2+B2@B2/2)
    residual = -np.trace(c@(h-h0-l-w))
    assert_allclose(exact,(r+cross-qform(x)+residual).real,atol=2e-11)
    print("PASS  SU(3) Ward cancellation, positive Hessian and determinant identity")


def gaussian_flow_checks():
    n=12
    a=rng.normal(size=(n,n))
    h=a@a.T+np.eye(n)
    sigma=np.linalg.inv(h)
    v=rng.normal(size=(n,n))
    v=(v+v.T)/80
    x=sigma@v
    # Finite truncation through order 20.
    u=np.eye(n)
    term=u.copy()
    for k in range(1,21):
        term=-(1-1/(2*k))*(x@term)
        u+=term
    assert_allclose(u@sigma@u.T,np.linalg.inv(h+v),atol=2e-13)
    print("PASS  covariance transport without a commutativity assumption")


def shift_checks():
    n=7
    lam = 0.75
    r = rng.normal(size=(n,4))
    h = rng.normal(size=(n,4))
    c = 1.333
    K = rng.normal(size=(r.size,r.size))
    K = K.T @ K
    def action(v):
        v2 = np.sum(v*v,axis=1)
        return v.ravel()@K@v.ravel()/2 + lam*np.sum(v2*v2-12*c*v2+24*c*c)
    L = lambda t: action(r)-action(r-t*h)
    diff=L(2)-4*L(1)+6*L(0)-4*L(-1)+L(-2)
    assert_allclose(diff,-24*lam*np.sum(np.sum(h*h,axis=1)**2),atol=1e-9)
    print("PASS  quartic translation response and Wick normalization")


def line_cumulants():
    """Compare the entropy integral with the two cumulants of a quartic density."""
    from scipy.special import roots_legendre
    u, weights = roots_legendre(768)
    x, weights = 16*u, 16*weights
    for a, b, c, d in ((.6, 0., 1., 0.), (.45, .35, -.75, .23), (1., -.4, .9, .8)):
        log_p = -a*x**4 + b*x**3 + c*x**2 + d*x
        log_p -= np.log(weights @ np.exp(log_p))
        p = np.exp(log_p)
        mean = weights @ (p*x)
        z = x - mean
        var = weights @ (p*z**2)
        third = weights @ (p*z**3)
        fourth = weights @ (p*z**4) - 3*var**2
        log_q = -z**2/(2*var) - .5*np.log(2*np.pi*var)
        entropy = weights @ ((p - np.exp(log_q))*(log_p - log_q))
        assert entropy > 0
        assert_allclose(entropy, (b-4*a*mean)*third - a*fourth, atol=1e-10, rtol=1e-10)
        if b == d == 0:
            assert abs(third) < 1e-12 and fourth < 0
    print("PASS  third and fourth conditional cumulants and symmetrized entropy")


if __name__ == "__main__":
    color_checks()
    grid_checks()
    determinant_checks(4)
    gaussian_flow_checks()
    shift_checks()
    line_cumulants()
