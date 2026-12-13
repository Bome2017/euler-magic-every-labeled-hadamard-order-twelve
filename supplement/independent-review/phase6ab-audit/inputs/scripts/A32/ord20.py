# Order 20 (or other n): per regular labeling, both components. Frames tried in order: identity (det +1), R = quaternion
# reflection diag(-1,1,..) (det -1), then random signed permutations of the needed determinant, up to maxtries each.
# Each frame: Theorem 33.2 certificate (g3, comp, x8fin) and direct Criterion 32.3 (20 random roots).
import sys,random,json; sys.path.insert(0,'/home/user/tc/A32'); import cert2 as c2, numpy as np
from collections import Counter
seed,n,N,maxtries=map(int,sys.argv[1:5]); base_ix=int(sys.argv[5]) if len(sys.argv)>5 else -1
random.seed(seed); c2.setp(); fl=c2.fl; P=c2.P
def base():
    b=fl.pc.bases[n]; return b[base_ix] if base_ix>=0 else random.choice(b)
def detsign(C):
    return 1 if fl.pc.detp(C%P)==1 else -1
def frame_of_sign(s):
    while True:
        C=fl.signed_perm(n)
        if detsign(C)==s: return C
def cls(c,d):
    if not c['g3']: return 'gradient'
    if d>0: return 'success'
    if c['comp']: return 'compression'
    if not c['x8fin']: return 'X8 not certified finite'
    return 'CONTRADICTION'
tally=Counter(); hard=[]; k=0
while k<N:
    H=fl.pc.rand_equiv(base()); sig=fl.pc.rand_sig(n)
    if not fl.pc.regular(H,sig): tally['skipped singular']+=1; continue
    k+=1; rec={}
    R=np.eye(n,dtype=np.int64); R[0,0]=P-1
    for s,C0 in ((1,np.eye(n,dtype=np.int64)),(-1,R)):
        hist=[]; C=C0
        for t in range(maxtries):
            F,_=fl.forms(H,sig,C); c=c2.certify2(F); d=c2.direct(F,20) if c['g3'] else 0
            hist.append(cls(c,d))
            if hist[-1]=='success': break
            C=frame_of_sign(s)
        rec[s]=hist
        tally['det %+d first frame: %s'%(s,hist[0])]+=1
        tally['det %+d success within %d frames'%(s,maxtries)]+=hist[-1]=='success'
    if any(h[0]!='success' for h in rec.values()): hard.append((k,rec))
print(json.dumps(dict(seed=seed,n=n,base=base_ix,labelings=N,tally=dict(sorted(tally.items())))),flush=True)
for h in hard: print(json.dumps(h))
