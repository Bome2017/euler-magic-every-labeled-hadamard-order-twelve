"""Exact polar-flag and degree-eight curve certificate.
Input: order-12 signed-block omission 85 from phase6x-audit/patterns/misses.jsonl,
commit 23a323ebdc937f79b9c2f0c3afb9aad3c6570d3d.
Requires Python 3 and SymPy. Run with assertions enabled.
All matrix and polynomial identity checks use exact arithmetic.
The coordinate-aligned modular flag is lifted after a Cayley perturbation
congruent to identity modulo 101. No geometric pencil rank test is used.
"""
import sympy as S, random, math
from functools import reduce
from math import gcd
p=101
H=S.Matrix([[1 if c=='+' else -1 for c in s] for s in [
"+++-+--++--+","--++++++++-+","-++-+-+--+++","-+-++-++----","++--+++++++-","+--++-+-+-++","+-+-+++-----","+-+++--+-++-","----+---++--","++++--+-++--","-+++++--+-+-","++-+++---+-+"
]])
sig=[1,0,4,11,2,10,9,8,7,6,5,3]
assert H*H.T==12*S.eye(12)
pi=[6,7,9,0,3,2,10,5,11,4,1,8]
sg=[-1,1,-1,-1,-1,1,-1,-1,1,-1,1,1]
C0=S.zeros(12)
for i in range(12): C0[pi[i],i]=sg[i]
def cj(x): return [x[0]]+[-t for t in x[1:]]
def cd(x,y):
    if len(x)==1:return [x[0]*y[0]]
    h=len(x)//2;a,b,c,d=x[:h],x[h:],y[:h],y[h:]
    return [u-v for u,v in zip(cd(a,c),cd(cj(d),b))]+[u+v for u,v in zip(cd(d,a),cd(b,cj(c)))]
def Lm(n):
    E=[[int(i==j) for i in range(n)] for j in range(n)]
    return [S.Matrix.hstack(*[S.Matrix(cd(e,f)) for f in E]) for e in E]
L4,L8=Lm(4),Lm(8)
I=S.eye(12); Q=S.diag(*([1]*4+[0]*8)); M0=2*Q-I
e=S.Matrix([1,0,0,0,1,0,0,0,0,0,0,0])
def ratmod(x):
    x=S.Rational(x)
    return int(x.p)*pow(int(x.q),-1,p)%p
def rref_mod(A):
    m,n=A.shape
    a=[[ratmod(A[i,j]) for j in range(n)] for i in range(m)]
    piv=[];r=0
    for j in range(n):
        k=next((i for i in range(r,m) if a[i][j]),None)
        if k is None:continue
        a[r],a[k]=a[k],a[r];u=pow(a[r][j],-1,p);a[r]=[u*x%p for x in a[r]]
        for i in range(m):
            if i!=r and a[i][j]:
                v=a[i][j];a[i]=[(x-v*y)%p for x,y in zip(a[i],a[r])]
        piv.append(j);r+=1
        if r==m:break
    return piv
def stack(rows): return S.Matrix.vstack(*[r.T for r in rows])
def evalq(F,v):return (v.T*F*v)[0]
def lift(A, vmod):
    piv=rref_mod(A)
    assert len(piv)==A.rows
    free=[j for j in range(A.cols) if j not in piv]
    out=S.zeros(A.cols,1)
    for j in free:out[j]=vmod[j]
    x=A[:,piv].inv()*(-A[:,free]*out[free,0])
    for j,t in zip(piv,x):out[j]=t
    assert A*out==S.zeros(A.rows,1)
    assert list(map(ratmod,out))==[x%p for x in vmod]
    return out

rec=[]
_lift=lift
def lift(A,vmod):
    piv=rref_mod(A)
    d=ratmod(A[:,piv].det())
    print("chart",A.shape,"pivots",piv,"pivot minor mod p",d)
    assert d!=0
    return _lift(A,vmod)
def primitive(v):
    den=S.ilcm(*[x.q for x in v])
    w=v*den
    d=gcd(*map(int,w))
    return w/d
def make_forms(C):
    B=[S.diag(L,S.zeros(8)) for L in L4]+[S.diag(S.zeros(4),L) for L in L8]
    A=[C*X*C.T*H for X in B]
    D=S.Matrix([[X[i,i] for X in A] for i in range(12)])
    N=S.Matrix([[X[i,sig[i]] for X in A] for i in range(12)])
    forms=[M0,D.T*D-12*Q,N.T*N-12*Q]
    assert all(evalq(F,e)==0 for F in forms)
    return A,forms
# Perturb the conjugator in its original component, with identity reduction modulo 101.
rng=random.Random(722)
K=S.zeros(12)
for i in range(12):
    for j in range(i+1,12):
        K[i,j]=101*rng.choice([-1,0,1])
        K[j,i]=-K[i,j]
C=C0*(I-K)*(I+K).inv()
assert C*C.T==I and C.det()==C0.det()
assert C.applyfunc(ratmod)==C0.applyfunc(ratmod)
A,F=make_forms(C)
vmod=[2,27,17,82,2,44,45,34,90,39,84,87]
wmod=[67,41,22,89,24,58,26,65,100,11,95,87]
v=lift(stack([M*e for M in F]),vmod)
print("v tangent verified", [ratmod(evalq(M,v)) for M in F])
G0=F[0]
H1,H2=[M-evalq(M,v)/evalq(G0,v)*G0 for M in F[1:]]
w=lift(stack([H1*e,H2*e,H1*v,H2*v]),wmod)
print("root transverse, child eval",ratmod((e.T*G0*w)[0]),ratmod(evalq(H1,w)),ratmod(evalq(H2,w)))
G1=H1
J=H2-evalq(H2,w)/evalq(G1,w)*G1
W2=stack([H1*e,H2*e,J*v])
T2=S.Matrix.vstack(W2,(J*w).T)
print("rank tests", len(rref_mod(W2)),len(rref_mod(T2)),len(rref_mod(S.Matrix.vstack(T2,(G1*v).T))))
s=next(x for x in T2.nullspace() if ratmod((v.T*G1*x)[0])!=0)
u=next(x for x in W2.nullspace() if ratmod((w.T*J*x)[0])!=0)
vel=sum((v[i]*A[i] for i in range(12)),S.zeros(12))
cell=[2*H[i,j]*vel[i,j] for i in range(12) for j in range(12)]
print("distinct derivatives",len(set(cell)),"nonzero pivot tests",ratmod((w.T*J*u)[0]),ratmod((v.T*G1*s)[0]))

print("C entries all p-integral:", all(S.Rational(x).q%p for x in C))
print("det(I+K) mod p", ratmod((I+K).det()))
print("G0(v) mod p",ratmod(evalq(G0,v)),"G1(w) mod p",ratmod(evalq(G1,w)))
for name,Mx in [("W2",W2),("T2",T2),("T2+G1v",S.Matrix.vstack(T2,(G1*v).T))]:
    piv=rref_mod(Mx); print(name,"pivots",piv,"pivot minor mod p",ratmod(Mx[:,piv].det()))
print("s p-integral",all(S.Rational(x).q%p for x in s),"u p-integral",all(S.Rational(x).q%p for x in u))
print("B_G0(e,w) mod p",ratmod((e.T*G0*w)[0]))
print("H1(w),H2(w) mod p",ratmod(evalq(H1,w)),ratmod(evalq(H2,w)))
print("v reduces to vmod",[ratmod(x) for x in v]==vmod,"w reduces to wmod",[ratmod(x) for x in w]==wmod)
