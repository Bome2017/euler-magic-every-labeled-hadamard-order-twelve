# Control: order 12, random labelings x (identity + random signed-permutation frames). Theorem 33.2 prediction vs
# direct Criterion 32.3 at 20 random roots. A predicted failure with a success, or a predicted success with no success
# in 20 roots, is reported.
import sys,random,json; sys.path.insert(0,'/home/user/tc/A32'); import cert2 as c2, numpy as np
from collections import Counter
seed,n,N,nfr=map(int,sys.argv[1:5]); random.seed(seed); c2.setp(); fl=c2.fl
tally=Counter(); bad=[]
def base(n):
    if n in fl.pc.bases: return random.choice(fl.pc.bases[n])
    return {28:fl.paley2(13),36:fl.paley2(17),44:fl.pc.paley1(43)}[n]
k=0
while k<N:
    H=fl.pc.rand_equiv(base(n)); sig=fl.pc.rand_sig(n)
    if not fl.pc.regular(H,sig): continue
    k+=1
    for fi,C in enumerate([np.eye(n,dtype=np.int64)]+[fl.signed_perm(n) for _ in range(nfr-1)]):
        F,_=fl.forms(H,sig,C); c=c2.certify2(F)
        d=c2.direct(F) if c['g3'] else 0
        key=('identity' if fi==0 else 'other')+' g3=%s'%c['g3']
        if c['g3']: key+=' comp=%s x8fin=%s'%(c['comp'],c['x8fin'])
        key+=' direct=%s'%('yes' if d>0 else 'no'); tally[key]+=1
        if c['g3'] and c['x8fin'] and (c['comp']==(d>0)): bad.append((k,fi,c,d))
print(json.dumps(dict(seed=seed,n=n,labelings=N,frames=nfr,tally=dict(sorted(tally.items())),contradictions=len(bad))),flush=True)
for b in bad: print(b)
