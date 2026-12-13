# Hardness scan: per regular labeling, test M random signed-permutation frames (both determinant signs mixed) and record
# the failing fraction and failure classes. Prints the labelings with the most failures (with H, sig for replay).
import sys,random,json; sys.path.insert(0,'/home/user/tc/A32'); import cert2 as c2, numpy as np
from collections import Counter
seed,n,N,M,base_ix=map(int,sys.argv[1:6]); random.seed(seed); c2.setp(); fl=c2.fl; P=c2.P
tally=Counter(); worst=[]; k=0
while k<N:
    H=fl.pc.rand_equiv(fl.pc.bases[n][base_ix] if n in fl.pc.bases else fl.paley2(13)); sig=fl.pc.rand_sig(n)
    if not fl.pc.regular(H,sig): continue
    k+=1; fails=Counter()
    for C in [np.eye(n,dtype=np.int64)]+[fl.signed_perm(n) for _ in range(M-1)]:
        F,_=fl.forms(H,sig,C); c=c2.certify2(F)
        if not c['g3']: fails['gradient']+=1; continue
        if c2.direct(F,10)>0: continue
        fails['compression' if c['comp'] else ('X8 uncertified' if not c['x8fin'] else 'CONTRADICTION')]+=1
    nf=sum(fails.values()); tally['frames']+=M; tally['failed frames']+=nf
    for key,v in fails.items(): tally[key]+=v
    tally['labelings with a failing frame']+=nf>0
    worst.append((nf,k,dict(fails),np.array(H).tolist(),list(map(int,sig))))
    worst=sorted(worst,key=lambda w:-w[0])[:5]
print(json.dumps(dict(seed=seed,n=n,base=base_ix,labelings=N,frames_per=M,tally=dict(tally))),flush=True)
for w in worst: print(json.dumps(w))
