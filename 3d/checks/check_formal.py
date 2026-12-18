"""Numerical consistency checks of the one-loop comparison in formal.tex.

This is an independent diagnostic at depth zero, without claim to constitute
a proof.  The nontrivial block has a gauge color and its matching imaginary
scalar.  There are three copies.  The radial scalar is a separate block.
Each fiber matrix is in orthonormal counting coordinates.
"""
from itertools import permutations, product
import numpy as np
from scipy.linalg import block_diag, null_space, solve

def adj(a):
    return a.conj().T

def square(a):
    return adj(a) @ a

def t2(M):
    a, b, c = M
    x = solve(a, b, assume_a="pos")
    return np.trace(solve(a, c, assume_a="pos") - .5*x@x).real

def split(M, n):
    A, B, C = ([h[:n,:n] for h in M], [h[:n,n:] for h in M],
               [h[n:,n:] for h in M])
    X = []
    for j in range(3):
        X.append(solve(A[0], B[j] - sum(A[k]@X[j-k] for k in range(1,j+1)),
                       assume_a="pos"))
    S = [C[j] - sum(adj(B[k])@X[j-k] for k in range(j+1))
         for j in range(3)]
    return t2(A), t2(S)

def count(L, p, lam, kappa, J=6):
    M = (L-1)//2
    axes = range(3)
    modes = np.array(list(product(range(-M,M+1), repeat=3)))
    N = len(modes)
    kl = (p+2*np.pi*modes)/L
    qp = np.expm1(1j*p)[:,None]
    q = np.expm1(1j*kl).T
    assert np.min(abs(q))>1e-12
    delta = (abs(q)**2).sum(axis=0)
    d = np.vstack([np.diag(qi) for qi in q])
    F = np.exp((1j*modes)@kl.T)/np.sqrt(N)
    assert np.max(abs(square(F)-np.eye(N)))<1e-12
    identity = np.eye(N)
    root = np.ones((1,N))/np.sqrt(N)

    # Mean signed directional edge counts on Fourier waves.  Other
    # coordinates are sampled at the independent end distribution once
    # that coordinate was traversed, and at the start distribution until then.
    def box(width):
        return (np.sinc(width*kl/(2*np.pi))/np.sinc(kl/(2*np.pi))).T
    def paths(a,b):
        result = np.zeros_like(q)
        for perm in permutations(axes):
            for s,i in enumerate(perm):
                term = (b[i]-a[i])/q[i]
                for j in perm[:s]:
                    term *= b[j]
                for j in perm[s+1:]:
                    term *= a[j]
                result[i] += term/6
        return result
    w = box(L)**J
    wide = box(2*(J+3)*L+1)
    frame = (paths(np.ones_like(wide),wide) + paths(wide,w)).reshape(1,-1)/np.sqrt(N)
    Q0 = np.prod(w,axis=0)[None,:]/np.sqrt(N)
    Q1 = block_diag(*[Q0 * (qp[i,0]/q[i]) for i in axes])
    Qr = Q1 - qp@frame
    assert np.max(abs(frame@d - Q0 + root))<1e-12
    assert np.max(abs(Qr@d - qp@root))<1e-12

    # Tree with coordinate paths in order 0,1,2, rooted at the center.
    lookup = {tuple(x): i for i,x in enumerate(modes)}
    deleted = []
    for x in modes:
        nz = np.flatnonzero(x)
        if len(nz):
            i = nz[-1]
            base = x.copy()
            if x[i]>0:
                base[i] -= 1
            deleted.append(i*N+lookup[tuple(base)])
    assert len(set(deleted))==N-1
    tree = np.delete(block_diag(*[adj(F)]*3), deleted, axis=1)
    landau = null_space(adj(d))
    coarse = null_space(adj(qp))

    # One gauge-Goldstone component.  Order A, h, B, H.
    A,h,B,H = np.split(np.eye(4*N+4),[3*N,4*N,4*N+3],axis=0)
    Maxwell = np.diag(np.tile(delta,3))-d@adj(d)
    noise_B = B - Qr@A
    noise_H = H - L*Q0@h
    noise_t = -L*frame@A
    c = kappa/L
    h0 = adj(A)@Maxwell@A + square(d@h) + c*(square(noise_B)+square(noise_H))
    cross = adj(d@h)@A + c*adj(noise_H)@noise_t
    h1 = cross + adj(cross)
    h2 = square(A) + (4*lam)*square(h) + c*square(noise_t)
    G0 = np.vstack([-d, np.zeros((N,N)), -qp@root, np.zeros((1,N))])
    G1 = np.vstack([np.zeros((3*N,N)), identity, np.zeros((3,N)), L*root])
    ward = max(np.max(abs(x)) for x in
               [h0@G0,h0@G1+h1@G0,h1@G1+h2@G0])
    E1 = block_diag(landau,identity,np.eye(4))
    E2 = block_diag(tree,identity,coarse,np.eye(1))
    mats = (h0,h1,h2)
    trans = [adj(E1)@hessian@E1 for hessian in mats]
    gauge = [adj(E2)@hessian@E2 for hessian in mats]
    tc, ts = split(gauge, tree.shape[1]+N)
    expected = (2+4*lam)*np.sum(1/delta)
    errs = [abs(t2(trans)-expected), abs(t2(gauge)-expected),
            abs(tc+ts-expected)]

    # The fourth scalar is radial and does not mix with the gauge slice.
    h,H = np.split(np.eye(N+1),[N],axis=0)
    radial = (square(d@h)+c*square(H-L*Q0@h),
              np.zeros((N+1,N+1)), (12*lam)*square(h))
    rc,rs = split(radial,N)
    expected_total = (3+12*lam)*np.sum(1/delta)
    conditional = .5*(3*tc+rc)
    complement = .5*(3*ts+rs)
    errs.append(abs(conditional+complement-expected_total))
    relative = max(errs)/expected_total
    print(f"L={L} p={np.array2string(p)} lambda={lam} kappa={kappa} "
          f"ward={ward:.3g} relative={relative:.3g} "
          f"alias={expected_total:.9g} cond={conditional:.9g} schur={complement:.9g}")
    assert ward<5e-11 and relative<1e-9

if __name__ == "__main__":
    count(3,np.array([.84,-.41,.92]),.5,1.0)
    count(3,np.array([.07,.02,-.13]),2.,3.0)
    count(3,np.array([-.6,2.8,-3.13]),.07,.4)
    count(5,np.array([-.6,2.8,-3.13]),.07,.4)
