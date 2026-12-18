"""Finite exhaustive check of the up and down rule in pugraph:fail."""
from itertools import product
from collections import deque


def grid(r,s):
    sites=list(product(range(r),range(s)))
    nbrs={i:sorted({sites.index(((p[0]+u)%r,(p[1]+v)%s))
                    for u,v in product([-1,0,1],repeat=2)}-{i})
          for i,p in enumerate(sites)}
    return nbrs


def families(nbrs,H):
    for h in product(range(H),repeat=len(nbrs)):
        if all(abs(h[i]-h[j])<=1 for i in nbrs for j in nbrs[i]):
            yield sum(1 << (i*H+h[i]) for i in nbrs)


def reachable(nbrs,H,bad):
    def blocked(i,t): return bad & (1<<(i*H+t))
    q=deque((i,0) for i in nbrs)
    prev={a:None for a in q}
    while q:
        i,t=q.popleft()
        if t==H:
            cert=[]
            node=(i,t)
            edges=0
            while prev[node] is not None:
                nxt=prev[node]
                edges+=1
                if nxt[1]<node[1]:cert.append(nxt)
                node=nxt
            assert edges>=H and len(set(cert))>=edges/2
            assert all(blocked(*x) for x in cert)
            return False
        moves=[(i,t+1)] if blocked(i,t) else []
        if t:moves += [(j,t-1) for j in nbrs[i]]
        for v in moves:
            if v not in prev:
                prev[v]=(i,t)
                q.append(v)
    h=[max(t for j,t in prev if i==j) for i in nbrs]
    assert all(not blocked(i,h[i]) for i in nbrs)
    assert all(abs(h[i]-h[j])<=1 for i in nbrs for j in nbrs[i])
    return True


def verify(r,s,H):
    nbrs=grid(r,s)
    masks=list(families(nbrs,H))
    total=1 << (r*s*H)
    assert len(masks)<=H*3**(r*s-1)
    failures=0
    for bad in range(total):
        found=reachable(nbrs,H,bad)
        assert found==any((bad&f)==0 for f in masks)
        failures+=not found
    print(f"grid {r} x {s}, {H} levels. Checked {total} masks, {len(masks)} sheets, {failures} obstruction paths.")


if __name__=="__main__":
    for case in [(2,2,3),(2,2,4),(4,1,4),(5,1,3)]:verify(*case)
