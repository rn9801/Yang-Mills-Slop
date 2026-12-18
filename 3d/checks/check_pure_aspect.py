"""Check the rectangular one-step counting factors in puasp:step."""
import numpy as np
from itertools import product
from math import prod

J=6
kappa=4.
rng=np.random.default_rng(2176893)
err={}
def check(name,a,b):
    err[name]=max(err.get(name,0.),float(np.max(np.abs(np.asarray(a)-np.asarray(b)))))
def aliases(p,l):
    return np.asarray([(p+2*np.pi*np.asarray(j))/np.asarray(l)
                        for j in product(*[range(-int(u//2),int(u//2)+1) for u in l])])
def q(k):
    return np.expm1(1j*k)
def filt(k,l):
    E=np.expm1(1j*k*l)/np.expm1(1j*k)
    b=np.prod(np.sinc(k*l/(2*np.pi))/np.sinc(k/(2*np.pi)),axis=1)**J
    return b,E
def G(p,prefix):
    pref=np.ones(3,dtype=int);out=np.zeros(3)
    for step in reversed(prefix):
        k=aliases(p,pref);b,E=filt(k,pref)
        out+=np.sum(abs(b[:,None]*E)**2,axis=0)/prod(pref)**(4/3)/kappa
        pref*=np.asarray(step)
    k=aliases(p,pref);b,E=filt(k,pref)
    return out+np.sum(abs(b[:,None]*E)**2/np.sum(abs(q(k))**2,axis=1)[:,None],axis=0)/prod(pref)**(4/3)
def D(q):
    x,y,z=q
    return np.array(((-y,x,0),(-z,0,x),(0,-z,y)))
def rho(q,G):
    return np.sum(abs(q)**2/G)
def H(q,G):
    return np.diag(1./(G[[0,0,1]]*G[[1,2,2]])/rho(q,G))
def adj(a):return a.T.conj()
def run(p,l,prefix):
    k=aliases(p,l);q0=q(k);b,E=filt(k,l)
    mult=prod(l)**(-4/3)
    Gin=np.array([G(k1,prefix) for k1 in k]);Gout=G(p,prefix+[l])
    check("covariance",np.ones(3)/kappa+mult*np.sum(abs(b[:,None]*E)**2*Gin,axis=0),Gout)
    Q=q(p);Dout=D(Q);Hout=H(Q,Gout);Kout=adj(Dout)@Hout@Dout
    W=b*np.mean(Gin,axis=1)/np.sum(b*b*np.mean(Gin,axis=1))
    Pi=Hout@Dout@np.diag(Gout)@adj(Dout)
    out=0
    for j,(qq,gg) in enumerate(zip(q0,Gin)):
        F=np.diag(b[j]*E[j]);F2=np.diag(b[j]*E[j,[0,0,1]]*E[j,[1,2,2]])
        Di=D(qq);Hi=H(qq,gg);Ki=adj(Di)@Hi@Di
        check("chain",F2@Di,Dout@F)
        lam=Q.conj()/Gout/rho(Q,Gout)
        A=mult*np.diag(gg)@adj(F)@Kout+W[j]*np.outer(qq,lam)
        Y=mult*b[j]**2*rho(Q,Gout)/rho(qq,gg)
        T=mult*(Hi@Di@np.diag(gg)@adj(F)@adj(Dout)+Y*adj(F2)@(np.eye(3)-Pi))
        out=out+F@A
        check("stationarity",Ki@A,mult*adj(F)@Kout)
        check("dual-left",adj(Di)@T,mult*adj(F)@adj(Dout))
        check("dual-right",T@Hout@Dout,Hi@Di@A)
        if j==len(k)//2:
            P=np.prod([np.ones(3)]+[np.asarray(a) for a in prefix],axis=0)
            s=prod(P)**(2/3)*np.sum(abs(q(k[j]/P))**2)
            Ghat=gg*s
            c=prod(l)**(1/3)
            aa=abs(E[j]*b[j]/c)**2*Ghat
            Ghout=Gout*(c*c*s)
            check("pole-cancellation",mult*Y*adj(F2)@Hout@F2,
                       Hi@np.diag((aa/Ghout)[[0,0,1]]*(aa/Ghout)[[1,2,2]]))
    check("centering",out,np.eye(3)-Kout/kappa)
for a,b in [(3,5),(5,3),(3,7),(7,3)]:
    for i in range(4):
        p=rng.uniform(.12,2.9,size=3)*rng.choice([-1,1],size=3)
        run(p,(a,b,a),[])
        run(p,(a,b,b),[(a,b,a)])
print("32 rectangular alias checks")
for name,v in err.items():print(f"{name:>20} {v:.4g}")
assert max(err.values())<5e-11
