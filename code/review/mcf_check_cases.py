"""Opus 5.6's mcf_check.py (review, 12-29), printing a verdict for every case."""
import json,math,sys,collections
import numpy as np, keyed_dp as K, folds as F
C=sys.argv[1]
def plain(n,s,p):
    k=s*s; d=math.gcd(p-1,n) ; st=n//d
    dp={}; dp=np.zeros((k+1,2*k+1,d),object); dp[0,k,0]=1
    for o in K.orbs(n,p):
        z=len(o)
        if z>k: continue
        sg=sum(o)%n; assert sg%st==0; c=sg//st; new=dp.copy()
        new[z:,z:]+=np.roll(dp[:-z,:-z],c,2); new[z:,:-z]+=np.roll(dp[:-z,z:],-c,2); dp=new
    return dp[k,k+s,0]
cc=json.load(open(C+'/composite_counts.json')); bad=0
for r in cc:
    n,s,g=r[1],r[2],r[3]
    ps=[q for q in range(2,s+1) if s%q==0 and all(q%t for t in range(2,q))]
    assert math.gcd(n,s)==1
    gen=lambda a:{pow(a,i,n) for i in range(n)}
    M=set.intersection(*[gen(q) for q in ps])
    if gen(g)!=M: bad+=1; print('group differs',r, gen(g)<=M)
print(len(cc),'composite cases; bad groups',bad)
cnt=collections.Counter(); keyed=0
for l in open(C+'/exact_results_mcf.jsonl'):
    r=json.loads(l); n,s,p,m=r['n'],r['s'],r['p'],r.get('key_fold')
    if p==1: cnt['g=1']+=1
    if m is None: c=plain(n,s,p); tag='plain'
    else:
        V,_=K.folds(n,s,p,m); V0=F.valid_folds(n,s,p,m); tag='keyed'
        if len(V)!=len(V0) or len(V)!=r['valid_folds']: print('FOLDS DIFF',r['case']); tag='folddiff'
        c=K.count(n,s,p,m,V)
    ok=c==r['normalized']; cnt[tag,ok]+=1
    print('OK' if ok else 'MISMATCH',r['case'],tag,m,r['normalized'],c,flush=True)
    if r['cws']: print('cws',r['case'],r['cws'],r['proper'])
print(cnt)
