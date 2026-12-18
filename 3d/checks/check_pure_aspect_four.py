"""Check the rectangular one-step counting factors in higgsasp:pair."""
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
    Q=np.expm1(1j*k)
    return np.append(Q,0.) if Q.ndim==1 else np.column_stack((Q,np.zeros(len(Q))))
def filt(k,l):
    E=np.expm1(1j*k*l)/np.expm1(1j*k)
    b=np.prod(np.sinc(k*l/(2*np.pi))/np.sinc(k/(2*np.pi)),axis=1)**J
    return b,np.column_stack((E,np.full(len(k),prod(l)**(1/3))))
def G(p,prefix):
    pref=np.ones(3,dtype=int);out=np.zeros(4)
    for step in reversed(prefix):
        k=aliases(p,pref);b,E=filt(k,pref)
        out+=np.sum(abs(b[:,None]*E)**2,axis=0)/prod(pref)**(4/3)/kappa
        pref*=np.asarray(step)
    k=aliases(p,pref);b,E=filt(k,pref)
    return out+np.sum(abs(b[:,None]*E)**2/np.sum(abs(q(k))**2,axis=1)[:,None],axis=0)/prod(pref)**(4/3)
S0=[0,0,0,1,1,2]
S1=[1,2,3,2,3,3]
def D(q):
    return np.array([q[i]*np.eye(4)[j]-q[j]*np.eye(4)[i] for i,j in zip(S0,S1)])
def rho(q,G):
    return np.sum(abs(q)**2/G)
def H(q,G):
    return np.diag(1./(G[S0]*G[S1])/rho(q,G))
def adj(a):return a.T.conj()
def run(p,l,prefix):
    k=aliases(p,l);q0=q(k);b,E=filt(k,l)
    mult=prod(l)**(-4/3)
    Gin=np.array([G(k1,prefix) for k1 in k]);Gout=G(p,prefix+[l])
    check("covariance",np.ones(4)/kappa+mult*np.sum(abs(b[:,None]*E)**2*Gin,axis=0),Gout)
    Q=q(p);Dout=D(Q);Hout=H(Q,Gout);Kout=adj(Dout)@Hout@Dout
    W=b*Gin[:,3]/np.sum(b*b*Gin[:,3])
    Pi=Hout@Dout@np.diag(Gout)@adj(Dout)
    out=0
    for j,(qq,gg) in enumerate(zip(q0,Gin)):
        F=np.diag(b[j]*E[j]);F2=np.diag(b[j]*E[j,S0]*E[j,S1])
        Di=D(qq);Hi=H(qq,gg);Ki=adj(Di)@Hi@Di
        check("chain",F2@Di,Dout@F)
        lam=Q.conj()/Gout/rho(Q,Gout)
        A=mult*np.diag(gg)@adj(F)@Kout+W[j]*np.outer(qq,lam)
        Y=mult*b[j]**2*rho(Q,Gout)/rho(qq,gg)
        T=mult*(Hi@Di@np.diag(gg)@adj(F)@adj(Dout)+Y*adj(F2)@(np.eye(6)-Pi))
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
                       Hi@np.diag((aa/Ghout)[S0]*(aa/Ghout)[S1]))
    check("centering",out,np.eye(4)-Kout/kappa)
for a,b in [(3,5),(5,3),(3,7),(7,3)]:
    for i in range(4):
        p=rng.uniform(.12,2.9,size=3)*rng.choice([-1,1],size=3)
        run(p,(a,b,a),[])
        run(p,(a,b,b),[(a,b,a)])
print("32 coupled rectangular alias checks")
for name,v in err.items():print(f"{name:>20} {v:.4g}")
assert max(err.values())<5e-11
