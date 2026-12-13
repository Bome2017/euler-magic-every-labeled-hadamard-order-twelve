# Minimum rank of nonzero members of the net <F0,FD,FA> at aligned frames, over all points of P^2(F_p).
import sys,random,json,numpy as np
sys.path.insert(0,'.'); import flag as fl
from collections import Counter
seed,n,N,pr=map(int,sys.argv[1:5]); random.seed(seed); fl.setp(pr)
def pts(p):
    yield (1,0,0)
    for a in range(p): yield (a,1,0)
    for a in range(p):
        for b in range(p): yield (a,b,1)
out=Counter(); offdiag=0; k=0; worst=[]
while k<N:
    H=fl.pc.rand_equiv(random.choice(fl.pc.bases[n])); sig=fl.pc.rand_sig(n)
    if not fl.pc.regular(H,sig): continue
    k+=1; C=fl.signed_perm(n); F,_=fl.forms(H,sig,C)
    offdiag+=int(any(np.any(M[:4,4:]%pr) for M in F))
    mn=99; dist=Counter()
    for l in pts(pr):
        M=sum(c*Mi for c,Mi in zip(l,F))%pr; r=fl.rank(M); dist[r]+=1; mn=min(mn,r)
        if r<=9: worst.append((k,l,r,fl.rank(M[:4,:4]),fl.rank(M[4:,4:])))
    out[mn]+=1
print(json.dumps(dict(n=n,p=pr,labelings=N,frames_with_q_u_coupling=offdiag,min_rank_hist=dict(out),low_points=worst[:12])),flush=True)
