"""Finite checks of the two-probe identity and link reflection conventions.
Run beside check_energy.py with Python 3, NumPy and SciPy. No limit estimates are
deduced from these finite checks.
"""

from fractions import Fraction as Q
from itertools import combinations, product
from math import prod

import numpy as np
from numpy.testing import assert_allclose

from check_energy import ONE, quat, conj, unit


def field_checks():
    rng = np.random.default_rng(20261218)
    L, B, N = 3, 4, 8
    shape = (L, B, N)
    g, lam, rho, mass = 0.84, 0.7, 0.18, -0.33
    cuts = (0, N//2)
    masks = np.zeros(shape, dtype=bool)
    masks[:, :, cuts] = True

    def hop(u, i):
        return np.roll(u, -1, axis=i)

    def action(U, h, cut=False):
        r2 = np.sum(h*h, axis=-1)
        value = lam*np.sum((r2-rho)**2)
        for i in range(3):
            grad = quat(U[i], hop(h, i))-h
            use = ~masks if cut and i == 2 else np.ones_like(masks)
            value += 0.5*np.sum(grad[use]**2)
        for i, j in combinations(range(3), 2):
            face = quat(quat(U[i],hop(U[j],i)),conj(quat(U[j],hop(U[i],j))))
            use = ~masks if cut and j == 2 else np.ones_like(masks)
            value += .5*np.sum((face[use]-ONE)**2)
        return value/(g*g) + mass*np.sum(r2)

    def gauge(U,h):
        left = np.broadcast_to(ONE, h.shape).copy()
        left[:,:,1] = U[2,:,:,0]
        left[:,:,N//2] = conj(U[2,:,:,N//2])
        out = [quat(quat(left,u),conj(hop(left,i))) for i,u in enumerate(U)]
        return np.array(out),quat(left,h)

    def reflect(U,h,r):
        t1 = (r - np.arange(N))%N
        t2 = (t1-1)%N
        return np.array([U[0][:,:,t1],U[1][:,:,t1],conj(U[2][:,:,t2])]),h[:,:,t1]

    def boundary(U,h,ts):
        return np.concatenate([v[:,:,ts].reshape(-1) for v in (h,U[0],U[1])])

    def word(U,h,t):
        hz = h[0,0,t]
        spatial = quat(conj(hz),quat(U[0,0,0,t], h[1,0,t]))
        temporal = quat(conj(hz),quat(U[2,0,0,t], h[0,0,t+1]))
        return spatial[0]+1j*temporal[1]

    for _ in range(24):
        h = rng.normal(size=shape+(4,))
        U = unit(rng.normal(size=(3,)+shape+(4,)))
        a = action(U,h)
        V,H = gauge(U,h)
        assert_allclose(V[2][masks], np.broadcast_to(ONE,V[2][masks].shape), atol=1e-14)
        assert_allclose(action(V,H), a, atol=1e-10)
        assert_allclose(word(V,H,1),word(U,h,1), atol=1e-12)

        bplus = boundary(V,H,[1,N//2])
        bminus = boundary(V,H,[0,N//2+1])
        # The link norms squared are one, so these Gaussian diagonals also
        # account for every constant Wilson contribution across a cut.
        delta = bplus - bminus
        assert_allclose(a,action(V,H,cut=True)+0.5*np.dot(delta,delta)/(g*g),
                        atol=1e-10)
        VR,HR = reflect(V,H,1)
        assert_allclose(boundary(VR,HR,[1,N//2]),bminus)
        assert_allclose(boundary(VR,HR,[0,N//2+1]),bplus)
        assert_allclose(action(VR,HR),a,atol=1e-10)
        assert_allclose(word(*reflect(U,h,1),1),word(*reflect(U,h,0),0),atol=1e-12)
        assert_allclose(word(*reflect(U,h,0),0).imag,-word(U,h,-1).imag,
                        atol=1e-12)

    x = rng.normal(size=(16,7))/3
    gaussian = np.exp(-np.sum((x[:,None]-x[None,:])**2,axis=-1)/(2*g*g))
    assert min(np.linalg.eigvalsh(gaussian)) > 0
    print("PASS  Both interfaces, cut gauge, cross term, reflected current and Gram kernel")


def subsets(xs):
    xs = tuple(xs)
    for k in range(len(xs)+1):
        yield from combinations(xs,k)


def clusters(labels):
    todo = set(range(len(labels)))
    while todo:
        root = todo.pop()
        group = {root}
        frontier = [root]
        while frontier:
            x = frontier.pop()
            more = {y for y in todo if labels[x][0] & labels[y][0]}
            group |= more
            todo -= more
            frontier.extend(more)
        yield group


def probe_checks():
    # Small open chain in which each site may be a flag. Conditional on that
    # set, the initial forced factors below represent the unique initial
    # components. Include cases where the probes coincide or bridge several
    # original components. The two amplitudes remain independent.
    sites = set(range(7))
    cases = [({0,3,5},{1,3,6}), ({2,3},{2,3}), ({0,1},{5,6})]
    s = (Q(1,100), Q(-1,200))
    for probes in cases:
        partition, grad1, grad2, grad12 = [Q(0)]*4
        for flagged in subsets(sites):
            flags = set(flagged)
            single = [(sites & {x-1,x,x+1},{x},Q(x+2,16)) for x in flagged]
            def merged(lst):
                return [(set().union(*(lst[i][0] for i in group)),
                         set().union(*(lst[i][1] for i in group)),
                         prod(lst[i][2] for i in group)) for group in clusters(lst)]
            forced = merged(single)
            obs = [sum((x+1)*(3 if x in flags else -1) for x in X) for X in probes]
            bare = prod(x[2] for x in forced)
            exact = bare * prod(1+z*a for z,a in zip(s,obs))
            good = prod(1+s[i]*obs[i] for i,X in enumerate(probes) if not X & flags)
            choices = [(X,set(),s[i]*obs[i]) for i,X in enumerate(probes) if X & flags]
            # Enumerate the isolated forced products, including old exclusions
            # and their exact predicate on the newly enlarged support.
            catalog = []
            for old,extra in product(subsets(forced),subsets(choices)):
                group = merged(old+extra)
                if len(group)!=1 or not old:
                    continue
                X,D,c = group[0]
                if X & flags == D:
                    catalog.append((X,D,c))
            assembled = Q(0)
            for selected in subsets(catalog):
                if set().union(*(x[1] for x in selected)) != flags:
                    continue
                if any(a[0]&b[0] for a,b in combinations(selected,2)):
                    continue
                assembled += prod(x[2] for x in selected)
            assert good*assembled == exact
            partition += bare
            grad1 += bare*obs[0]
            grad2 += bare*obs[1]
            grad12 += bare*prod(obs)
        if probes[0]==probes[1]:
            assert grad1 == grad2
            assert grad12/partition - grad1*grad2/partition**2 > 0
    print("PASS  Exact two-probe assembly in 384 flag configurations, including identical probes")



def localized_resolvent_checks():
    """Check the noncommuting determinant identity and localized deletion cost."""
    from scipy.integrate import quad
    n, radius = 20, 2
    shifts = np.eye(n)-np.roll(np.eye(n),1,axis=0)
    full = shifts.T@np.diag(np.linspace(.4,1.4,n))@shifts+np.eye(n)
    def logpart(deleted):
        active = [x for x in range(n) if x not in deleted]
        blocks = []
        loc = 0
        for i,x in enumerate(active):
            local = [j for j,y in enumerate(active) if min(abs(x-y), n-abs(x-y)) <= radius]
            p = [active[j] for j in local]
            vals,vecs = np.linalg.eigh(full[np.ix_(p,p)])
            piv = vecs[local.index(i)]
            loc += (piv*piv)@np.log(vals)
            blocks.append((local,vals,vecs,piv))
        def local_rows(mult):
            Q = np.zeros((len(active),len(active)))
            for i,(where,values,v,piv) in enumerate(blocks):
                Q[i,where] = (piv*mult(values))@v.T
            return Q
        return loc, full[np.ix_(active,active)], local_rows
    l0,_,_=logpart({})
    lx,_,_=logpart({0})
    ly,_,_=logpart({8})
    lxy,h,rows = logpart({0,8})
    assert_allclose(lxy-l0,lx+ly-2*l0,atol=2e-13)
    m = rows(lambda e:e**(-.5))
    m = (m+m.T)*.5
    assert np.min(np.linalg.eigvalsh(m))>0
    assert np.linalg.norm(m@h-h@m) > 1.e-6
    identity = np.eye(h.shape[0])
    def p(s):
        q = rows(lambda e:1/(s+e))
        r = identity-q@(h+s*identity)
        assert np.linalg.norm(r)<.6
        # Sum the trace series R^k Q, beginning with k=1, by iteration.
        y = r@q
        value = 0.
        for _ in range(60):
            value += np.trace(y)
            y = r@y
        return value
    tail,err = quad(p,0,np.inf,epsabs=1e-11)
    assert err < 1.e-9
    assert_allclose(lxy-tail,np.linalg.slogdet(h)[1],atol=3e-12)
    rhs = .5*(-lxy+tail+np.linalg.slogdet(m@h@m)[1])
    assert_allclose(rhs,np.linalg.slogdet(m)[1],atol=3e-12)
    print("PASS  Local resolvent, noncommuting determinant and localized deletion cost")


if __name__ == "__main__":
    field_checks()
    probe_checks()
    localized_resolvent_checks()
