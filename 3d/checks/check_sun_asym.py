"""Independent checks for the regular tube and central saddle in sun_asym.tex."""
from itertools import combinations, product

import numpy as np
from numpy.testing import assert_allclose
from scipy.linalg import null_space
from scipy.sparse import csr_matrix, diags, hstack
from scipy.sparse.linalg import splu

from check_sun_small import fourier, logdet, twist_data


def check_regular(periods, phase, metric):
    d, curl, N, _, S = twist_data(periods, phase)
    V = np.prod(periods)
    Q = curl.getH() @ diags(np.repeat(metric, V)) @ curl
    free, symbol, lap = fourier(periods, phase, metric)
    sites = np.array(list(product(*map(range, periods))))
    if np.linalg.norm(phase) < 1e-14:
        assert_allclose(logdet(S.getH() @ Q @ S), free, atol=5e-10)
        return
    wraps = np.zeros((3*V, 3))
    for i in range(3):
        wraps[i*V:(i+1)*V, i] = sites[:, i] == periods[i]-1
    assert_allclose(N @ wraps, np.eye(3))
    sigma = np.exp(1j*np.array(phase))-1
    assert_allclose(d @ np.ones(V), wraps @ sigma, atol=1e-14)
    normal = null_space(sigma.conj().reshape(1, -1))
    assert_allclose(normal.conj().T @ normal, np.eye(2), atol=1e-13)
    B = hstack([csr_matrix(wraps @ normal), S], format="csr")
    L = hstack([d, B], format="csr")
    assert_allclose(logdet(L), np.log(np.linalg.norm(sigma)), atol=1e-10)
    spectral = free+np.linalg.slogdet(symbol[0])[1]-2*np.log(lap[0])
    assert_allclose(logdet(B.getH() @ Q @ B),
                    spectral+2*np.log(np.linalg.norm(sigma)), atol=1e-8)


def check_central(periods):
    V = np.prod(periods)
    d, curl, _, _, S = twist_data(periods, np.zeros(3))
    T = curl @ S
    Q = T.getH() @ T
    sites = np.array(list(product(*map(range, periods))))
    faces = []
    flat = []
    for i, k in combinations(range(3), 2):
        faces.append((sites[:, i] == periods[i]-1) &
                     (sites[:, k] == periods[k]-1))
        flat.append(np.full(V, 1/(periods[i]*periods[k])))
    K = np.concatenate(faces).astype(float)
    flat = np.concatenate(flat)
    y0 = -splu(Q.tocsc()).solve(T.getH() @ K)
    assert_allclose(K+T @ y0, flat, atol=1e-12)
    assert_allclose(np.linalg.norm(K+T @ y0)**2,
                    V*sum(1/(a*b)**2 for a,b in combinations(periods, 2)),
                    atol=1e-12)
    assert_allclose((curl @ d).toarray(), 0., atol=1e-13)


def cutoff_grid(M, shape, phase):
    n = np.array(shape)*M
    d = [4*np.sin((2*np.pi*np.arange(a)+y)/(2*a))**2
         for a,y in zip(n, phase)]
    lap = d[0][:,None,None]+d[1][None,:,None]+d[2][None,None,:]
    lap[0,0,0] = 1
    return np.log(lap).sum() - 2*np.log(M)


def check_finite_part(shape):
    # Subtract the extensive part without a precomputed infinite-volume integral.
    for phase in ([0.,0.,0.], [1e-9,0.,1e-9], [.45,-1.6,1.99],
                  [np.pi,np.pi,np.pi]):
        vals = [cutoff_grid(M,shape,phase) for M in (8,16,32,64)]
        js = np.array([(8*a-b)/7 for a,b in zip(vals,vals[1:])])
        print('PASS  finite part', shape, phase, np.round(js, 6))
        assert abs(js[-1]-js[-2]) < .02


def main():
    for shape in ((3, 4, 5), (4, 4, 4), (6, 7, 8)):
        check_central(shape)
        for phase in ([0.,0.,0.], [1e-2,0.,1e-2], [.45,-1.6,1.99],
                      [np.pi,0.,-np.pi]):
            for metric in ([1.,1.,1.], [.22,1.1,1.7]):
                check_regular(shape, phase, metric)
        print('PASS  normal Jacobian, transverse determinant, central shift', shape)
    for shape in ((1,2,2), (2,2,2)):
        check_finite_part(shape)


if __name__ == '__main__':
    main()
