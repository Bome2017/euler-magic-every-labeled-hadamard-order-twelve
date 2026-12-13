# Adversarial frames: signed-permutation frames at which F2 fails (I4, W_D, W_A dependent: the order-12 obstruction
# pattern). For each, classify by Theorem 33.2 and test direct success; also record whether both W are scalar.
import sys,random,json; sys.path.insert(0,'/home/user/tc/A32'); import blockcrit as bc, numpy as np
from collections import Counter
seed,n,N,M,bi=map(int,sys.argv[1:6]); random.seed(seed); fl=bc.fl; fl.setp(bc.P); P=bc.P
def scalar(X): return not np.any((X-X[0,0]*np.eye(4,dtype=np.int64))%P)
t=Counter(); k=0
while k<N:
    H=fl.pc.rand_equiv(fl.pc.bases[n][bi]); sig=fl.pc.rand_sig(n)
    if not fl.pc.regular(H,sig): continue
    k+=1
    for C in [np.eye(n,dtype=np.int64)]+[fl.signed_perm(n) for _ in range(M-1)]:
        F,_=fl.forms(H,sig,C)
        if bc.F2(F): continue
        c=bc.cert2.certify2(F); d=bc.cert2.direct(F,20) if c['g3'] else 0
        key='WD,WA scalar' if scalar(F[1][:4,:4]) and scalar(F[2][:4,:4]) else 'dependent, not both scalar'
        t['F2-failing frames: '+key]+=1
        t['%s | g3=%s comp=%s x8fin=%s direct=%s'%(key,c['g3'],c.get('comp'),c.get('x8fin'),d>0)]+=1
print(json.dumps(dict(seed=seed,n=n,base=bi,labelings=N,frames_per=M,tally=dict(sorted(t.items())))),flush=True)
