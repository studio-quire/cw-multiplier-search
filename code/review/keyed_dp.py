"""Independent: (1) all valid folds mod key_fold by a different enumeration; (2) exact number of p-invariant signed sets with
support k, sum s, sigma=0 whose fold is a valid fold, by DP; compare to 'normalized' of keyed runs."""
import json, math, sys, time
import numpy as np, numba as nb
def orbs(n,p):
    left=set(range(n)); out=[]
    while left:
        x=min(left); o={x}; y=x*p%n
        while y!=x: o.add(y); y=y*p%n
        left-=o; out.append(sorted(o))
    return out
@nb.njit
def dfs(z,B,k,s,m,lab,reps,out,cap):
    # squares-only pruning, smallest orbits first except last solved by sum; char-free autocorrelation check
    L=len(z); v=np.zeros(L,np.int64); sq=np.zeros(L+1,np.int64); sm=np.zeros(L+1,np.int64)
    cnt=0; nodes=0; b=np.zeros(m,np.int64)
    d=0; v[0]=-B-1
    while d>=0:
        if d==L-1:
            nodes+=1
            r=s-sm[d]
            if r%z[d]==0:
                x=r//z[d]
                if abs(x)<=B and sq[d]+z[d]*x*x==k:
                    v[d]=x
                    sg=0
                    for t in range(m): b[t]=v[lab[t]]; sg+=t*b[t]
                    ok = sg%m==0
                    if ok:
                        for sh in range(1,m):
                            c=0
                            for t in range(m): c+=b[t]*b[t-sh]
                            if c!=0: ok=False; break
                    if ok:
                        if cnt<cap: out[cnt]=b
                        cnt+=1
            d-=1; continue
        v[d]+=1
        if v[d]>B: d-=1; continue
        q=sq[d]+z[d]*v[d]*v[d]
        if q>k:
            if v[d]>0: d-=1
            continue
        sq[d+1]=q; sm[d+1]=sm[d]+z[d]*v[d]; d+=1
        if d<L-1: v[d]=-B-1
    return cnt,nodes
def folds(n,s,p,m):
    O=orbs(m,p); O.sort(key=len, reverse=True)
    z=np.array([len(o) for o in O]); lab=np.zeros(m,np.int64)
    for i,o in enumerate(O): lab[o]=i
    out=np.zeros((5000,m),np.int64)
    B=min(n//m,s)
    c,nodes=dfs(z,B,s*s,s,m,lab,lab,out,5000); assert c<=5000
    return out[:c],nodes
def count(n,s,p,m,V):
    k=s*s; O=orbs(m,p); d=math.gcd(p-1,n); st=n//d
    above=[[] for _ in O]; lab={x:i for i,o in enumerate(O) for x in o}
    for o in orbs(n,p): above[lab[o[0]%m]].append(o)
    G=[]
    for o,ab in zip(O,above):
        lz=len(o); F=n//m
        # poly[supp][fold+F][sig]
        P={(0,0,0):1}
        for a in ab:
            z=len(a); f=z//lz; assert z%lz==0; sg=sum(a)%n; assert sg%st==0; c=sg//st
            N=dict(P)
            for (q,u,g),w in P.items():
                if q+z<=k:
                    for e in(1,-1):
                        K=(q+z,u+e*f,(g+e*c)%d); N[K]=N.get(K,0)+w
            P=N
        G.append(P)
    tot=0
    for b in V:
        cur=np.zeros((k+1,d),object); cur[0,0]=1
        for o,P in zip(O,G):
            nw=np.zeros((k+1,d),object); bv=int(b[o[0]])
            for (q,u,g),w in P.items():
                if u==bv: nw[q:]+=np.roll(cur[:k+1-q],g,axis=1)*w
            cur=nw
        tot+=cur[k,0]
    return tot
if __name__=="__main__":
    import folds as F
    for l in open(sys.argv[1]):
        r=json.loads(l); m=r.get('key_fold')
        if m is None: continue
        n,s,p=r['n'],r['s'],r['p']; t=time.time()
        V0=F.valid_folds(n,s,p,m); V,nodes=folds(n,s,p,m)
        same=set(map(tuple,V.tolist()))==set(tuple(int(x) for x in v) for v in V0)
        c=count(n,s,p,m,V)
        print(r['case'],'m',m,'folds',len(V0),len(V),'same' if same else 'DIFF','normalized',r['normalized'],'dp',c,'ok' if c==r['normalized'] else 'MISMATCH','nodes',nodes,round(time.time()-t,1),flush=True)
