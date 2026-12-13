# Independent direct polar-descent flag test (steps 1-5 of San's 04:41Z message) for the mixed quaternion-octonion
# family of order n = 8k+4 over GF(p). Forms: M0 = diag(I4,-I8), MD = Dm^T Dm - n Eq, MA = Am^T Am - n Eq (12 variables).
# A pass at a GF(p)-point C that is the reduction of a p-integral rational orthogonal C (signed permutations; products of
# reflections in vectors with v.v a unit) lifts to a rational successful flag (unit pivot minors, see note 32).
import numpy as np, random, sys, json, importlib.util
spec=importlib.util.spec_from_file_location('pc','/home/user/tc/A29/work/pencil.py'); pc=importlib.util.module_from_spec(spec)
_argv=sys.argv; sys.argv=['x','1','101']; spec.loader.exec_module(pc); sys.argv=_argv
P=101
def setp(q):
    global P; P=q; pc.p=q
def rank(M): return pc.rankp(np.array(M,dtype=np.int64)%P)
def kernel(M):
    """basis of right kernel of M over GF(P) (rows = equations)"""
    A=np.array(M,dtype=np.int64)%P; m,n=A.shape; piv=[]; r=0
    for c in range(n):
        nz=np.nonzero(A[r:,c])[0]
        if len(nz)==0: continue
        k=r+nz[0]; A[[r,k]]=A[[k,r]]; A[r]=(A[r]*pow(int(A[r,c]),-1,P))%P
        f=A[:,c].copy(); f[r]=0; A=(A-np.outer(f,A[r]))%P; piv.append(c); r+=1
        if r==m: break
    free=[c for c in range(n) if c not in piv]; B=[]
    for fc in free:
        x=np.zeros(n,dtype=np.int64); x[fc]=1
        for i,pc_ in enumerate(piv): x[pc_]=(-A[i,fc])%P
        B.append(x)
    return B
def q(M,x): return int(x%P@(M@(x%P)%P)%P)
def b(M,x,y): return int(x%P@(M@(y%P)%P)%P)
def rvec(B): 
    x=np.zeros(len(B[0]),dtype=np.int64)
    for v in B: x=(x+random.randrange(P)*v)%P
    return x
def forms(H,sig,C):
    n=len(H); gens=[]
    H=np.array(H,dtype=np.int64)%P
    for bb in range(12):
        B=np.zeros((n,n),dtype=np.int64)
        if bb<4: B[:4,:4]=pc.L4[bb]
        else:
            for s in range(4,n,8): B[s:s+8,s:s+8]=pc.L8[bb-4]
        gens.append((C@B%P)@C.T%P@H%P)
    Dm=np.array([[g[i,i] for g in gens] for i in range(n)],dtype=np.int64); Am=np.array([[g[i,sig[i]] for g in gens] for i in range(n)],dtype=np.int64)
    Eq=np.diag([1]*4+[0]*8).astype(np.int64)
    M0=np.diag([1]*4+[-1]*8).astype(np.int64)%P
    return [M0,(Dm.T@Dm-n*Eq)%P,(Am.T@Am-n*Eq)%P], gens
E=np.array([1,0,0,0,1,0,0,0,0,0,0,0],dtype=np.int64)
def flag_once(F):
    """one random attempt; returns (ok, stage) where stage names the first failed condition"""
    e=E
    if rank([M@e%P for M in F])<3: return False,'gradient'
    T=kernel([M@e%P for M in F]); v=rvec(T)
    # random basis of E: G0 and two others
    while True:
        R=np.array([[random.randrange(P) for _ in range(3)] for _ in range(3)])
        if pc.detp(R%P): break
    Fb=[sum(int(R[i,j])*F[j] for j in range(3))%P for i in range(3)]
    G0=Fb[0]; g=q(G0,v)
    if g==0: return False,'G0(v)'
    gi=pow(g,-1,P)
    H1,H2=[(M-(q(M,v)*gi%P)*G0)%P for M in Fb[1:]]
    R4=[H1@e%P,H2@e%P,H1@v%P,H2@v%P]
    if rank(R4)<4: return False,'rank4'
    w=rvec(kernel(R4))
    if b(G0,e,w)==0: return False,'B_G0(P,w)'
    h1,h2=q(H1,w),q(H2,w)
    if h1==0 and h2==0: return False,'child eval'
    # G1: random combination of H1,H2 with G1(w)!=0 ; J annihilates w
    while True:
        a1,a2=random.randrange(P),random.randrange(P)
        if (a1*h1+a2*h2)%P: break
    G1=(a1*H1+a2*H2)%P; J=(h2*H1-h1*H2)%P
    W2=[H1@e%P,H2@e%P,J@v%P]
    T2=W2+[J@w%P]
    if rank(T2)<4: return False,'rank-after-Jw'
    if rank(T2+[G1@v%P])<5: return False,'rank-after-G1v'
    return True,'ok'
def flag_test(F,tries=8):
    st=[]
    for t in range(tries):
        ok,s=flag_once(F); st.append(s)
        if ok: return True,t+1,st
    return False,tries,st
def signed_perm(n):
    Pm=list(range(n)); random.shuffle(Pm); C=np.zeros((n,n),dtype=np.int64)
    for i in range(n): C[Pm[i],i]=random.choice((1,P-1))
    return C
def rand_orth(n): return pc.rand_orth(n)
def paley2(qq):
    qr={(x*x)%qq for x in range(1,qq)}; chi=lambda x: 0 if x%qq==0 else (1 if x%qq in qr else -1)
    m=qq+1; Cc=[[0]+[1]*qq]+[[1]+[chi(j-i) for j in range(qq)] for i in range(qq)]
    n=2*m; H=[[0]*n for _ in range(n)]
    for i in range(m):
        for j in range(m):
            c=Cc[i][j]; blk=[[c,c],[c,-c]] if c else [[1,-1],[-1,-1]] if i==j else [[0,0],[0,0]]
            for a in range(2):
                for b_ in range(2): H[2*i+a][2*j+b_]=blk[a][b_]
    return H
def is_hadamard(H):
    A=np.array(H); n=len(H); return np.array_equal(A@A.T,n*np.eye(n,dtype=A.dtype))
# ---- San 05:17Z three-condition criterion for a fixed root choice (v, G) ----
def sym_vec(M):
    n=len(M); return np.array([M[i][j] for i in range(n) for j in range(i,n)],dtype=np.int64)%P
def crit3(F,v,R):
    """Root choice: v in T, basis Fb = R*F with pivot G = Fb[0]. Returns (stage,...) with stage 'ok' if
    1. rank T1 = 4, 2. G_P nonzero on S = ker T1, 3. H1|S, H2|S linearly independent."""
    e=E
    Fb=[sum(int(R[i][j])*F[j] for j in range(3))%P for i in range(3)]
    G=Fb[0]; g=q(G,v)
    if g==0: return 'G(v)'
    gi=pow(g,-1,P)
    H1,H2=[(M-(q(M,v)*gi%P)*G)%P for M in Fb[1:]]
    T1=[H1@e%P,H2@e%P,H1@v%P,H2@v%P]
    if rank(T1)<4: return 'rankT1'
    Sb=np.array(kernel(T1),dtype=np.int64).T      # 12 x 8
    if not np.any((G@e%P)@Sb%P): return 'G_P|S=0'
    R1=(Sb.T@H1%P)@Sb%P; R2=(Sb.T@H2%P)@Sb%P
    if rank([sym_vec(R1),sym_vec(R2)])<2: return 'H1,H2 dependent on S'
    return 'ok'
def rand_root(F):
    e=E; T=kernel([M@e%P for M in F]); v=rvec(T)
    while True:
        R=np.array([[random.randrange(P) for _ in range(3)] for _ in range(3)])
        if pc.detp(R%P): return v,R
def flag_from_root(F,v,R,tries=6):
    """complete a flag from a fixed root choice by random w (the child search the criterion replaces)"""
    e=E; Fb=[sum(int(R[i][j])*F[j] for j in range(3))%P for i in range(3)]
    G0=Fb[0]; g=q(G0,v)
    if g==0: return False
    gi=pow(g,-1,P); H1,H2=[(M-(q(M,v)*gi%P)*G0)%P for M in Fb[1:]]
    R4=[H1@e%P,H2@e%P,H1@v%P,H2@v%P]
    if rank(R4)<4: return False
    K=kernel(R4)
    for t in range(tries):
        w=rvec(K)
        if fl_b(G0,e,w)==0: continue
        h1,h2=q(H1,w),q(H2,w)
        if h1==0 and h2==0: continue
        J=(h2*H1-h1*H2)%P
        if rank(R4+[J@w%P])==5: return True
    return False
def fl_b(M,x,y): return b(M,x,y)
