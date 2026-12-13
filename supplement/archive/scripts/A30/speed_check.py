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
# Scale flag vectors and each matrix to primitive integral objects; ratios and transversality preserved.
v=primitive(v);w=primitive(w);s=primitive(s);u=primitive(u)
def intmat(M):
    d=S.ilcm(*[x.q for x in M])
    return M*d
G0,G1,J=map(intmat,[G0,G1,J])
print("flag vector bits", [max(abs(int(a)).bit_length() for a in x) for x in [v,w,s,u]])
print("form coefficient bits", [max(abs(int(a)).bit_length() for a in M) for M in [G0,G1,J]])
# Verify an explicit polynomial degree-eight homogeneous numerator.
def ints(M): return [[int(x) for x in row] for row in M.tolist()]
def ivec(v): return list(map(int,v))
def idot(a,b):return sum(x*y for x,y in zip(a,b))
def imv(A,x):return [idot(r,x) for r in A]
def ib(A,x,y):return idot(x,imv(A,y))
def iprim(X):
    d=0
    for r in X:
        for x in r:d=math.gcd(d,x)
        if d==1:break
    return [[x//d for x in r] for r in X] if d>1 else X
def qpoly(M,X):
    MX=[imv(M,x) for x in X]
    n=len(X)
    out=[0]*(2*n-1)
    for i in range(n):
        for j in range(i,n):out[i+j]+=(1 if i==j else 2)*idot(X[i],MX[j])
    return out
def bpoly(M,x,X):
    v=imv(M,x)
    return [idot(v,z) for z in X]
def mulvec(P,X):
    out=[[0]*12 for _ in range(len(P)+len(X)-1)]
    for i,a in enumerate(P):
        for j,b in enumerate(X):
            for k,vv in enumerate(b):out[i+j][k]+=a*vv
    return out
def subpoly(X,Y):
    assert len(X)==len(Y)
    return [[x-y for x,y in zip(a,b)] for a,b in zip(X,Y)]
def asc(M,base,X):
    a=qpoly(M,X)
    b=bpoly(M,base,X)
    Y=mulvec(a,[base])
    return subpoly(Y,mulvec([2*x for x in b],X)),a
iJ,iG1,iG0=map(ints,[J,G1,G0])
iv,iw,is_,iu,ie=map(ivec,[v,w,s,u,e])
B=ib(iJ,iw,iu);fu=ib(iJ,iu,iu)
ell=ivec(primitive(S.Matrix([2*B*x-fu*y for x,y in zip(iu,iw)])))
assert ib(iJ,ell,ell)==0 and ib(iJ,iw,ell)!=0
N=[iw,is_]
C2=iprim(subpoly(mulvec([2*x for x in bpoly(iJ,ell,N)],N),mulvec(qpoly(iJ,N),[ell])))
assert qpoly(iJ,C2)==[0]*5
C1,_=asc(iG1,iv,C2);C1=iprim(C1)
assert not any(qpoly(iG1,C1)) and not any(qpoly(iJ,C1))
Cnum,Cden=asc(iG0,ie,C1)
assert len(Cnum)==9 and Cden[0]!=0
# Cancel joint constant content, not different numerator/denominator scalings.
dd=math.gcd(*(x for a in Cnum for x in a),*Cden)
Cnum=[[x//dd for x in row] for row in Cnum]
Cden=[x//dd for x in Cden]
assert Cnum[0]==[x*Cden[0] for x in ie]
for M in F:
    assert not any(qpoly(ints(intmat(M)),Cnum))
der=[x-y*Cden[1] for x,y in zip(Cnum[1],ie)]
k=next(i for i,x in enumerate(iv) if x)
assert der[k] and all(der[j]*iv[k]==iv[j]*der[k] for j in range(12))
print("curve numerator and denominator degrees", max(i for i,row in enumerate(Cnum) if any(row)),max(i for i,x in enumerate(Cden) if x))
print("all three identities and nonzero separating derivative checked")
print("max coefficient bit length",max(abs(x).bit_length() for x in [*Cden,*(y for r in Cnum for y in r)]))
# --- phase 6aa speed check (appended; the program above is unchanged) ---
# Exact first-order speed of the program's curve: X(t)=Cnum(t)/Cden(t) has X'(0) = kappa * v (v primitive), where
# kappa = a0*a1, a1 = -2 B_G1(v,s)/G1(w) (level-1 ascent, leaf input direction s), a0 = -2 B_G0(e,w)/G0(v) (root ascent).
from fractions import Fraction as Fr
a1=Fr(-2*ib(iG1,iv,is_),ib(iG1,iw,iw)); a0=Fr(-2*ib(iG0,ie,iw),ib(iG0,iv,iv))
der0=[Fr(x,Cden[0]) for x in der]      # derivative of Cnum/Cden at 0 is (Cnum1 - e*Cden1)/Cden0
kap=a0*a1
assert all(d==kap*x for d,x in zip(der0,iv)), "speed formula fails"
print("speed identity X'(0) = a0*a1*v exact: True")
print("a0 numerator/denominator bits",a0.numerator.bit_length(),a0.denominator.bit_length(),"a1 bits",a1.numerator.bit_length(),a1.denominator.bit_length())
print("kappa = a0*a1 bits",kap.numerator.bit_length(),kap.denominator.bit_length(),"sign",1 if kap>0 else -1)
import json
json.dump(dict(a0=[str(a0.numerator),str(a0.denominator)],a1=[str(a1.numerator),str(a1.denominator)]),open('speeds_own.json','w'))
