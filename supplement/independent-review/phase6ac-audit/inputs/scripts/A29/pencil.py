# Experimental test of the pencil-rank condition for the mixed quaternion-octonion family at random regular labelings.
# For a labeling (H,sigma) of order n=8k+4 and a random conjugator C (product of random reflections over GF(p)), build the
# three 12x12 forms M0, MD, MA mod p, interpolate d(a,b,c)=det(aM0+bMD+cMA), and test the Macaulay matrix of its three partials
# times degree-20 monomials (693 x 528) for full rank mod p. Full rank mod p => no common zero of the partials over Qbar for the
# corresponding rational C... here C is only defined mod p, so a pass certifies the condition for the GF(p)-point C, i.e. it is
# evidence (experimental) that the open condition is nonempty for that labeling; exact rational certificates are the five controls.
import numpy as np, random, sys, json
p=int(sys.argv[2]) if len(sys.argv)>2 else 10007
random.seed(int(sys.argv[1]) if len(sys.argv)>1 else 1)
def conj(x): return [x[0]]+[-t for t in x[1:]]
def mul(x,y):
    if len(x)==1: return [x[0]*y[0]]
    h=len(x)//2; a,b,c,d=x[:h],x[h:],y[:h],y[h:]
    return [s-t for s,t in zip(mul(a,c),mul(conj(d),b))]+[s+t for s,t in zip(mul(d,a),mul(b,conj(c)))]
def Lmats(m):
    E=[[1 if i==j else 0 for i in range(m)] for j in range(m)]
    return np.array([[[mul(E[b],E[j])[i] for j in range(m)] for i in range(m)] for b in range(m)],dtype=np.int64)
L4,L8=Lmats(4),Lmats(8)
def mmp(A,B): return (A@B)%p
def detp(M):
    A=M.copy()%p; n=len(A); d=1
    for k in range(n):
        nz=np.nonzero(A[k:,k])[0]
        if len(nz)==0: return 0
        r=k+nz[0]
        if r!=k: A[[k,r]]=A[[r,k]]; d=-d
        d=d*int(A[k,k])%p; inv=pow(int(A[k,k]),-1,p)
        f=(A[k+1:,k]*inv)%p
        A[k+1:]=(A[k+1:]-np.outer(f,A[k]))%p
    return d%p
def rankp(M):
    A=M.copy()%p; r=0; rows,cols=A.shape
    for c in range(cols):
        nz=np.nonzero(A[r:,c])[0]
        if len(nz)==0: continue
        k=r+nz[0]; A[[r,k]]=A[[k,r]]
        A[r]=(A[r]*pow(int(A[r,c]),-1,p))%p
        f=A[:,c].copy(); f[r]=0
        A=(A-np.outer(f,A[r]))%p
        r+=1
        if r==rows: break
    return r
def rand_orth(n):
    C=np.eye(n,dtype=np.int64)
    for _ in range(n+random.randint(0,1)):
        while True:
            v=np.array([random.randrange(p) for _ in range(n)],dtype=np.int64); nv=int(v@v%p)
            if nv: break
        R=(np.eye(n,dtype=np.int64)-2*pow(nv,-1,p)*np.outer(v,v))%p
        C=mmp(C,R)
    return C
mons=[(i,j,31-i-j) for i in range(32) for j in range(32-i)]; ix={m:k for k,m in enumerate(mons)}
mult=[(i,j,20-i-j) for i in range(21) for j in range(21-i)]
V=np.array([[pow(i,j,p) for j in range(13)] for i in range(13)],dtype=object)
def inv_mod(M):
    n=len(M); A=[[int(x)%p for x in r]+[int(i==j) for j in range(n)] for i,r in enumerate(M)]
    for k in range(n):
        r=next(i for i in range(k,n) if A[i][k]); A[k],A[r]=A[r],A[k]; iv=pow(A[k][k],-1,p); A[k]=[x*iv%p for x in A[k]]
        for i in range(n):
            if i!=k and A[i][k]: f=A[i][k]; A[i]=[(x-f*y)%p for x,y in zip(A[i],A[k])]
    return np.array([r[n:] for r in A],dtype=object)
Vi=inv_mod(V)
def pencil_test(H,sig,C):
    n=len(H); gens=[]
    for b in range(12):
        B=np.zeros((n,n),dtype=np.int64)
        if b<4: B[:4,:4]=L4[b]
        else:
            for s in range(4,n,8): B[s:s+8,s:s+8]=L8[b-4]
        gens.append(mmp(mmp(mmp(C,B),C.T),H%p))
    assert np.array_equal((gens[0]+gens[4])%p,H%p)
    Dm=np.array([[g[i,i] for g in gens] for i in range(n)],dtype=np.int64); Am=np.array([[g[i,sig[i]] for g in gens] for i in range(n)],dtype=np.int64)
    Eq=np.diag([1]*4+[0]*8).astype(np.int64)
    M0=np.diag([1]*4+[-1]*8).astype(np.int64)%p
    MD=(mmp(Dm.T,Dm)-n*Eq)%p; MA=(mmp(Am.T,Am)-n*Eq)%p
    G=np.array([[detp((M0+x*MD+y*MA)%p) for y in range(13)] for x in range(13)],dtype=object)
    Cf=(Vi.dot(G).dot(Vi.T))%p
    assert all(Cf[i,j]==0 for i in range(13) for j in range(13) if i+j>12)
    d={(12-i-j,i,j):int(Cf[i,j]) for i in range(13) for j in range(13) if i+j<=12 and Cf[i,j]}
    parts=[]
    for s in range(3):
        P={}
        for m,cf in d.items():
            if m[s]>0:
                mm2=list(m); mm2[s]-=1; P[tuple(mm2)]=(P.get(tuple(mm2),0)+cf*m[s])%p
        parts.append(P)
    rowsM=np.zeros((3*len(mult),len(mons)),dtype=np.int64); r=0
    for P in parts:
        for m in mult:
            for mon,cf in P.items(): rowsM[r,ix[(m[0]+mon[0],m[1]+mon[1],m[2]+mon[2])]]=cf
            r+=1
    return rankp(rowsM), len(d)
def regular(H,sig):
    n=len(H)
    MD=[[H[i][j]*H[j][j] for j in range(n)] for i in range(n)]; MA=[[H[i][sig[j]]*H[j][sig[j]] for j in range(n)] for i in range(n)]
    fD=[MD[j][i]-MD[i][j] for i in range(n) for j in range(i+1,n)]; fA=[MA[j][i]-MA[i][j] for i in range(n) for j in range(i+1,n)]
    g=lambda u,v: sum(a*b for a,b in zip(u,v))
    return g(fD,fD)*g(fA,fA)-g(fD,fA)**2!=0
def rand_equiv(H):
    n=len(H); P=list(range(n)); Q=list(range(n)); random.shuffle(P); random.shuffle(Q)
    r=[random.choice((1,-1)) for _ in range(n)]; c=[random.choice((1,-1)) for _ in range(n)]
    return [[r[i]*c[j]*H[P[i]][Q[j]] for j in range(n)] for i in range(n)]
def rand_sig(n):
    idx=list(range(n)); random.shuffle(idx); s=[0]*n
    for k in range(0,n,2): s[idx[k]]=idx[k+1]; s[idx[k+1]]=idx[k]
    return s
def paley1(q):
    qr={(x*x)%q for x in range(1,q)}; chi=lambda x: 0 if x%q==0 else (1 if x%q in qr else -1)
    n=q+1; S=[[0]*n for _ in range(n)]
    for j in range(1,n): S[0][j]=1; S[j][0]=-1
    for i in range(q):
        for j in range(q): S[i+1][j+1]=chi(j-i)
    return [[S[i][j]+(1 if i==j else 0) for j in range(n)] for i in range(n)]
def paley2_20():
    F=[(a,b) for a in range(3) for b in range(3)]   # GF(9)=GF(3)[i], i^2=-1
    mulf=lambda x,y: ((x[0]*y[0]-x[1]*y[1])%3,(x[0]*y[1]+x[1]*y[0])%3)
    sq={mulf(x,x) for x in F if x!=(0,0)}
    chi=lambda x: 0 if x==(0,0) else (1 if x in sq else -1)
    sub=lambda x,y: ((x[0]-y[0])%3,(x[1]-y[1])%3)
    Q=[[chi(sub(x,y)) for y in F] for x in F]
    Cc=[[0]+[1]*9]+[[1]+Q[i] for i in range(9)]
    n=20; H=[[0]*n for _ in range(n)]
    for i in range(10):
        for j in range(10):
            c=Cc[i][j]; blk=[[c,c],[c,-c]] if c else [[1,-1],[-1,-1]] if i==j else [[0,0],[0,0]]
            for a in range(2):
                for b in range(2): H[2*i+a][2*j+b]=blk[a][b]
    return H
bases={12:[paley1(11)],20:[paley1(19),paley2_20()]}
for n,Hs in bases.items():
    for H in Hs: assert [[sum(H[i][k]*H[j][k] for k in range(n)) for j in range(n)] for i in range(n)]==[[n*(i==j) for j in range(n)] for i in range(n)]
if __name__=='__main__':
    n=int(sys.argv[3]); trials=int(sys.argv[4]); res=[]
    import time; t0=time.time()
    k=0
    while k<trials:
        H0=random.choice(bases[n]); H=rand_equiv(H0); sig=rand_sig(n)
        if not regular(H,sig): continue
        Hn=np.array(H,dtype=np.int64)
        for comp in (0,1):
            C=rand_orth(n)
            dt=detp(C); 
            if (dt==1)!=(comp==0):   # flip to requested component by a quaternion-coordinate reflection
                R=np.eye(n,dtype=np.int64); R[0,0]=p-1; C=mmp(C,R)
            rk,terms=pencil_test(Hn,sig,C)
            res.append(dict(n=n,base=bases[n].index(H0),comp=('+' if comp==0 else '-'),macaulay_rank=rk,full=rk==528,det_terms=terms))
            print(json.dumps(res[-1]),flush=True)
        k+=1
    print('SUMMARY',n,'labelings',trials,'tests',len(res),'full',sum(r['full'] for r in res),'time',round(time.time()-t0),flush=True)
