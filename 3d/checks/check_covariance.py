"""Numerical consistency checks of the exact vacuum covariance recursion in sharp_hessian.tex.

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

    h2 = square(A)+c*square(noise_t)  # on shell, no angular scalar mass
    # coarse Higgs direction fixed and radial modes separated
    E = block_diag(tree, identity, np.eye(3), np.zeros((1,0)))
    U = adj(E)@h0@E
    V = adj(E)@h1@E
    W = adj(E)@h2@E
    def schur(tot, n):
        a, b = tot[:-n,:-n], tot[:-n,-n:]
        return L*(tot[-n:,-n:]-adj(b)@solve(a,b,assume_a='pos'))
    for t in (.002,.033,.17,.6):
        r = L*t
        H_tree = schur(U+t*V+t**2*W, 3)
        G = np.eye(3)/kappa + (Q1@(adj(Q1)/(np.tile(delta,3)+t**2)[:,None]))/L
        G4 = 1/kappa+L*np.sum(abs(Q0)**2/(delta+t**2))
        C_vec = G + (G4/r**2)*qp@adj(qp)
        H_pred = np.linalg.inv(C_vec)
        Xrad = np.diag(delta+8*lam*t**2)
        rr = np.zeros((N+1,N+1),dtype=complex)
        rr[:-1,:-1] = Xrad
        rr += c*square(np.hstack([L*Q0,[[-1]]]))
        Hrad = schur(rr,1)[0,0]
        Crad = 1/kappa+L*np.sum(abs(Q0)**2/(delta+8*lam*t**2))
        err = np.linalg.norm(H_tree-H_pred)/np.linalg.norm(H_pred)
        longitudinal = abs((adj(qp)@(H_tree-H_pred)@qp)[0,0])/(r**2*np.linalg.norm(qp)**2)
        err_s = abs(Hrad*Crad-1)
        print(f"L={L} p={p} t={t} lambda={lam} kappa={kappa} "
              f"vector={err:.3g} longitudinal={longitudinal:.3g} scalar={err_s:.3g}")
        assert max(err,longitudinal,err_s)<1e-8
if __name__ == "__main__":
    count(3,np.array([.84,-.41,.92]),.5,1.0)
    count(3,np.array([.07,.02,-.13]),2.,3.0)
    count(3,np.array([-.6,2.8,-3.13]),.07,.4)
    count(5,np.array([-.6,2.8,-3.13]),.07,.4)
