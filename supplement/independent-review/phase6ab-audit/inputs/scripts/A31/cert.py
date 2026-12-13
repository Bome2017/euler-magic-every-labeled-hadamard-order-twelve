# Exact (over Q-bar) certificate for the hypotheses of Lemma 33.1 at one conjugator, via a modular Macaulay test.
#   C1:  (i) gradients F0_e, FD_e, FA_e independent, and  X8 ∩ Y9 = ∅ in P(N), where
#        X8 = {K : rank K <= 8},  Y9 = {K : rank [K | G] <= 9} = {K : rank(Pi0 K) <= 6},  G = [F0 e, FD e, FA e],
#        Pi0 = a 9x12 matrix whose rows span the annihilator of col(G).
#   X8 ∩ Y9 = ∅  <=>  no member of rank <= 7, and (b) holds at every rank-8 member (aug rank = r+2).  It implies the
#   hypotheses of Lemma 33.1 (no rank <= 6; (b) at ranks 7, 8) in the stronger form "no rank 7".
# Soundness: every generator is det(A K B) or det(A' Pi0 K B') with integer (mod-p) A, B: by Cauchy-Binet an element of
# the ideal of 9-minors of K, resp. 7-minors of Pi0 K. If the generators contain every monomial of some degree N mod p,
# their common zero set in P^2(F_p-bar) is empty; a point of X8 ∩ Y9 over Q-bar, scaled p-integrally, would reduce to one.
# (All data are reductions of p-integral rational data: C rational with p-unit denominators.)  Also certifies other strata.
import sys,random,numpy as np
sys.path.insert(0,'/home/user/tc/A30/flag'); import flag as fl
P=1000003; fl.setp(P)
def mons(d): return [(i,j,d-i-j) for i in range(d+1) for j in range(d+1-i)]
def solve_mod(A,y):
    A=[[int(x)%P for x in r]+[int(t)%P] for r,t in zip(A,y)]; n=len(A[0])-1
    for k in range(n):
        r=next(i for i in range(k,len(A)) if A[i][k]); A[k],A[r]=A[r],A[k]; iv=pow(A[k][k],-1,P); A[k]=[x*iv%P for x in A[k]]
        for i in range(len(A)):
            if i!=k and A[i][k]: f=A[i][k]; A[i]=[(x-f*z)%P for x,z in zip(A[i],A[k])]
    return [A[i][n] for i in range(n)]
_VC={}
def interp(fun,d):
    """coefficients (in mons(d) order) of the homogeneous degree-d form a,b,c -> fun(a,b,c), via c=1 triangular grid"""
    pts=[(x,y) for x in range(d+1) for y in range(d+1-x)]; ms=mons(d)
    if d not in _VC: _VC[d]=[[pow(x,i,P)*pow(y,j,P)%P for (i,j,k) in ms] for (x,y) in pts]
    return solve_mod(_VC[d],[fun(x,y,1) for (x,y) in pts])
def macaulay_empty(gens,Nmax=30):
    """gens: list of (degree, coeffs). True if some degree N<=Nmax has all monomials in the ideal (mod P)."""
    dmax=max(d for d,_ in gens)
    for N in range(dmax, Nmax+1):
        cols={m:k for k,m in enumerate(mons(N))}; rows=[]
        for d,c in gens:
            if d>N: continue
            for (i,j,k) in mons(N-d):
                r=np.zeros(len(cols),dtype=np.int64)
                for (a,b,cc),v in zip(mons(d),c):
                    if v: r[cols[(a+i,b+j,cc+k)]]=v
                rows.append(r)
        if len(rows)>=len(cols) and fl.pc.rankp(np.array(rows,dtype=np.int64))==len(cols): return N
    return None
def randmat(r,c): return np.array([[random.randrange(P) for _ in range(c)] for _ in range(r)],dtype=np.int64)
def certify(F,ngen=4,Nmax=30,which=('X8Y9',)):
    """F = [M0,MD,MA] mod P. Returns dict of results."""
    e=fl.E; G=np.array([M@e%P for M in F],dtype=np.int64)          # 3x12 (rows = gradients)
    out={'grad_rank':fl.rank(G)}
    if out['grad_rank']<3: return out
    Pi0=np.array(fl.kernel(G),dtype=np.int64)                        # 9x12, rows y with y.G^T = 0 (F symmetric)
    K=lambda a,b,c: (a*F[0]+b*F[1]+c*F[2])%P
    def minor_gens(r,proj=False):
        m=9 if proj else 12; res=[]
        for _ in range(ngen):
            A=randmat(r+1,m); B=randmat(12,r+1)
            if proj: f=lambda a,b,c,A=A,B=B: fl.pc.detp((A@Pi0%P)@K(a,b,c)%P@B%P)
            else: f=lambda a,b,c,A=A,B=B: fl.pc.detp(A@K(a,b,c)%P@B%P)
            res.append((r+1,interp(f,r+1)))
        return res
    for w in which:
        if w=='X8Y9': gens=minor_gens(8)+minor_gens(6,True)
        elif w=='X7Y8': gens=minor_gens(7)+minor_gens(5,True)
        elif w.startswith('X'): gens=minor_gens(int(w[1:]))                    # rank <= r locus
        out[w]=macaulay_empty(gens,Nmax)
    return out
if __name__=='__main__':
    random.seed(1)
    # sanity: random orthogonal frame at order 12 (expected generic) and the order-12 identity-frame counterexample
    D='/home/user/tc/A30/ex12/'
    Hf=list(map(int,open(D+'h12.txt').read().split())); H=[Hf[i*12:(i+1)*12] for i in range(12)]
    sigs=[list(map(int,l.split())) for l in open(D+'sig.txt') if l.strip()]
    Pm=[2,0,4,7,1,6,5,11,3,9,10,8]; X=[[H[i][Pm[j]] for j in range(12)] for i in range(12)]
    import time
    for name,C in [('counterexample identity',np.eye(12,dtype=np.int64)),('same labeling, random aligned',fl.signed_perm(12)),('same labeling, random orthogonal',fl.rand_orth(12))]:
        t=time.time(); F,_=fl.forms(X,sigs[1],C)
        print(name,certify(F,which=('X8Y9','X10','X9','X8','X6')),'%.1fs'%(time.time()-t),flush=True)
