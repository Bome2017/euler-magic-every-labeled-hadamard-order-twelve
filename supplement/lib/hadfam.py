# Shared tools for the mixed quaternion-octonion family at order n = 8k+4 (standalone copy for the supplement).
# Assembled without change of logic from the research scripts pencil.py (A29), flag.py (A30) and exq.py (A35);
# only file paths were made relative to this supplement. Modular routines work over GF(P); exact routines use SymPy.
import os, random
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); INPUTS=os.path.join(HERE,'..','inputs')
def load_inputs():
    Hf=list(map(int,open(os.path.join(INPUTS,'h12.txt')).read().split())); H=[Hf[i*12:(i+1)*12] for i in range(12)]
    sigs=[list(map(int,l.split())) for l in open(os.path.join(INPUTS,'sig.txt')) if l.strip()]
    return H,sigs
# Cayley-Dickson multiplication (pencil.py)
def conj(x): return [x[0]]+[-t for t in x[1:]]
def mul(x,y):
    if len(x)==1: return [x[0]*y[0]]
    h=len(x)//2; a,b,c,d=x[:h],x[h:],y[:h],y[h:]
    return [s-t for s,t in zip(mul(a,c),mul(conj(d),b))]+[s+t for s,t in zip(mul(d,a),mul(b,conj(c)))]
def Lmats(m):
    E=[[1 if i==j else 0 for i in range(m)] for j in range(m)]
    return np.array([[[mul(E[b],E[j])[i] for j in range(m)] for i in range(m)] for b in range(m)],dtype=np.int64)
L4,L8=Lmats(4),Lmats(8)
P=1000003
def setp(q):
    global P; P=q
def detp(M):
    A=np.array(M,dtype=np.int64)%P; n=len(A); d=1
    for k in range(n):
        nz=np.nonzero(A[k:,k])[0]
        if len(nz)==0: return 0
        r=k+nz[0]
        if r!=k: A[[k,r]]=A[[r,k]]; d=-d
        d=d*int(A[k,k])%P; inv=pow(int(A[k,k]),-1,P)
        f=(A[k+1:,k]*inv)%P
        A[k+1:]=(A[k+1:]-np.outer(f,A[k]))%P
    return d%P
def rank(M):
    A=np.array(M,dtype=np.int64)%P; r=0; rows,cols=A.shape
    for c in range(cols):
        nz=np.nonzero(A[r:,c])[0]
        if len(nz)==0: continue
        k=r+nz[0]; A[[r,k]]=A[[k,r]]
        A[r]=(A[r]*pow(int(A[r,c]),-1,P))%P
        f=A[:,c].copy(); f[r]=0
        A=(A-np.outer(f,A[r]))%P
        r+=1
        if r==rows: break
    return r
def q(M,x): return int(x%P@(M@(x%P)%P)%P)
def b(M,x,y): return int(x%P@(M@(y%P)%P)%P)
def forms(H,sig,C):
    """F0, FD, FA over GF(P) for the labeled matrix H (list of rows), involution sig and conjugator C (12x12 mod P)."""
    n=len(H); gens=[]; H=np.array(H,dtype=np.int64)%P
    for bb in range(12):
        B=np.zeros((n,n),dtype=np.int64)
        if bb<4: B[:4,:4]=L4[bb]
        else:
            for s in range(4,n,8): B[s:s+8,s:s+8]=L8[bb-4]
        gens.append((C@B%P)@C.T%P@H%P)
    Dm=np.array([[g[i,i] for g in gens] for i in range(n)],dtype=np.int64); Am=np.array([[g[i,sig[i]] for g in gens] for i in range(n)],dtype=np.int64)
    Eq=np.diag([1]*4+[0]*8).astype(np.int64); M0=np.diag([1]*4+[-1]*8).astype(np.int64)%P
    return [M0,(Dm.T@Dm-n*Eq)%P,(Am.T@Am-n*Eq)%P], gens
E=np.array([1,0,0,0,1,0,0,0,0,0,0,0],dtype=np.int64)
# exact versions (exq.py)
def lift(x,p=1000003): x=int(x)%p; return x if x<=p//2 else x-p
def forms_Q(X,sig,C):
    import sympy as sp
    n=len(X); X=sp.Matrix(X); C=sp.Matrix([[lift(x) for x in r] for r in C]); gens=[]
    for bb in range(12):
        B=sp.zeros(n,n)
        if bb<4: B[:4,:4]=sp.Matrix(L4[bb].tolist())
        else:
            for s in range(4,n,8): B[s:s+8,s:s+8]=sp.Matrix(L8[bb-4].tolist())
        gens.append(C*B*C.T*X)
    Dm=sp.Matrix(n,12,lambda i,j: gens[j][i,i]); Am=sp.Matrix(n,12,lambda i,j: gens[j][i,sig[i]])
    Eq=sp.diag(*([1]*4+[0]*8)); F0=sp.diag(*([1]*4+[-1]*8))
    return [F0, Dm.T*Dm-n*Eq, Am.T*Am-n*Eq]
def labeled(H,Pm): return [[H[i][Pm[j]] for j in range(12)] for i in range(12)]
def tangent_Q(F):
    import sympy as sp
    Ev=sp.Matrix([1,0,0,0,1,0,0,0,0,0,0,0])
    G=sp.Matrix.vstack(*[(M*Ev).T for M in F]); assert G.rank()==3
    return sp.Matrix.hstack(*G.nullspace())
