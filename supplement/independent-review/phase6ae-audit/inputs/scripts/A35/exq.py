# Exact characteristic-zero tools for the mixed order-12 family (phase 6ae). Integer forms F0, FD, FA at an integer
# signed-permutation frame C, the tangent space T over Q, the restricted net on T (9x9, P = e0+e4 in the radical, so its
# rank equals the rank of the induced form on U = T/<P>), and exact gcds of projected minors in Q[a,b,c].
import sys, random, json, importlib.util
import sympy as sp
sys.path.insert(0,'/home/user/tc/A29/work')
spec=importlib.util.spec_from_file_location('pc','/home/user/tc/A29/work/pencil.py'); pc=importlib.util.module_from_spec(spec)
_argv=sys.argv; sys.argv=['x','1','101']; spec.loader.exec_module(pc); sys.argv=_argv
D='/home/user/tc/A30/ex12/'
Hf=list(map(int,open(D+'h12.txt').read().split())); H12=[Hf[i*12:(i+1)*12] for i in range(12)]
SIGS=[list(map(int,l.split())) for l in open(D+'sig.txt') if l.strip()]
a,b,c,t=sp.symbols('a b c t')
def lift(x,P=1000003): x=int(x)%P; return x if x<=P//2 else x-P
def forms_Q(X,sig,C):
    n=len(X); X=sp.Matrix(X); C=sp.Matrix([[lift(x) for x in r] for r in C]); gens=[]
    for bb in range(12):
        B=sp.zeros(n,n)
        if bb<4: B[:4,:4]=sp.Matrix(pc.L4[bb].tolist())
        else:
            for s in range(4,n,8): B[s:s+8,s:s+8]=sp.Matrix(pc.L8[bb-4].tolist())
        gens.append(C*B*C.T*X)
    Dm=sp.Matrix(n,12,lambda i,j: gens[j][i,i]); Am=sp.Matrix(n,12,lambda i,j: gens[j][i,sig[i]])
    Eq=sp.diag(*([1]*4+[0]*8)); F0=sp.diag(*([1]*4+[-1]*8))
    return [F0, Dm.T*Dm-n*Eq, Am.T*Am-n*Eq]
def labeled(s,Pm): return [[H12[i][Pm[j]] for j in range(12)] for i in range(12)]
E=sp.Matrix([1,0,0,0,1,0,0,0,0,0,0,0])
def tangent(F):
    G=sp.Matrix.vstack(*[(M*E).T for M in F]); assert G.rank()==3
    ns=G.nullspace(); Tb=sp.Matrix.hstack(*ns); return Tb
def restricted(F,Tb): return [sp.simplify(Tb.T*M*Tb) for M in F]
def symvec(M): return [M[i,j] for i in range(M.rows) for j in range(i,M.cols)]
def compressed(R): return sp.Matrix([symvec(x) for x in R]).rank()<3
def net(R): return a*R[0]+b*R[1]+c*R[2]
def proj_minor_gcd(Mabc,k,nproj=8,rng=random.Random(7)):
    """gcd in Q[a,b,c] of nproj determinants det(A M B) with random small-integer projections (each a Z-combination of
    k x k minors by Cauchy-Binet). The true common factor of all k x k minors divides this gcd."""
    g=None; m=Mabc.rows
    for _ in range(nproj):
        A=sp.Matrix(k,m,lambda i,j: rng.randint(-9,9)); B=sp.Matrix(m,k,lambda i,j: rng.randint(-9,9))
        d=sp.Poly(sp.expand((A*Mabc*B).det(method='berkowitz')),a,b,c)
        if d.is_zero: continue
        g=d if g is None else sp.gcd(g,d)
        if g.total_degree()==0: break
    return g
def rank_on_line(Mabc,p0,p1):
    """rank over Q(t) of M on the projective line p0 + t p1 (p0, p1 rational 3-vectors)"""
    sub={a:p0[0]+t*p1[0], b:p0[1]+t*p1[1], c:p0[2]+t*p1[2]}
    from sympy.polys.matrices import DomainMatrix
    Mt=Mabc.subs(sub); K=sp.QQ.frac_field(t)
    return DomainMatrix.from_Matrix(Mt).convert_to(K).rank()
