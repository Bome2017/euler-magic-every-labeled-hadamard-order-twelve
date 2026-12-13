# Corollary 33.5 check at signed-permutation frames with scalar W_D, W_A (the order-12 obstruction pattern).
# L0 = members with zero quaternion block (2-dim). Checks: g3; F3 (no u-member of rank <= 6, so X8 = P(L0) and no
# compression); generic rank on P(L0) (>= value at a random point, <= 8); dim Lambda_K = r + 3 - rank[K|G] at a random
# point (an upper bound for the generic value) equals 2; base locus of L0 on T/<P> has codim 2: two basis quadrics
# restricted to T/<P> have rank >= 3 and are not proportional.
import sys,random,json; sys.path.insert(0,'/home/user/tc/A32'); import blockcrit as bc, numpy as np
from collections import Counter
seed,n,N,M,bi=map(int,sys.argv[1:6]); random.seed(seed); fl=bc.fl; fl.setp(bc.P); P=bc.P; cert2=bc.cert2
def scalar(X): return not np.any((X-X[0,0]*np.eye(4,dtype=np.int64))%P)
t=Counter(); k=0
while k<N:
    H=fl.pc.rand_equiv(fl.pc.bases[n][bi]); sig=fl.pc.rand_sig(n)
    if not fl.pc.regular(H,sig): continue
    k+=1
    for C in [np.eye(n,dtype=np.int64)]+[fl.signed_perm(n) for _ in range(M-1)]:
        F,_=fl.forms(H,sig,C)
        if not (scalar(F[1][:4,:4]) and scalar(F[2][:4,:4])): continue
        mu=[int(M_[0,0]%P) for M_ in F]                       # Kq = (mu . (a,b,c)) I
        L0=[np.array(x,dtype=np.int64) for x in fl.kernel([mu])]  # 2 coefficient vectors
        Q=[sum(int(x[i])*F[i] for i in range(3))%P for x in L0]
        g3=fl.rank(cert2.gradients(F))==3; F3=bc.unet_rank_le6_empty(F)
        K=(random.randrange(P)*Q[0]+random.randrange(P)*Q[1])%P; r=fl.rank(K)
        G=np.array(cert2.gradients(F)).T; aug=fl.rank(np.hstack([K,G])); lam=r+3-aug
        Tb=cert2.tangent_basis(F)                              # 12 x 9, contains P
        # quotient by P: complete to coordinates; restricted Gram on T, then rank and proportionality are unchanged by P (P in radical)
        R=[Tb.T@Qi%P@Tb%P for Qi in Q]; rk=[fl.rank(x) for x in R]
        prop=fl.rank([fl.sym_vec(R[0]),fl.sym_vec(R[1])])<2
        ok=g3 and F3 and r in (7,8) and lam==2 and min(rk)>=3 and not prop
        d=cert2.direct(F,20)
        t['scalar frames']+=1; t['corollary 33.5 certifies']+=ok; t['direct success']+=d>0
        t['detail g3=%s F3=%s r=%d lambda=%d ranks=%s proportional=%s'%(g3,F3,r,lam,rk,prop)]+=1
print(json.dumps(dict(seed=seed,n=n,base=bi,labelings=N,frames_per=M,tally=dict(sorted(t.items())))),flush=True)
