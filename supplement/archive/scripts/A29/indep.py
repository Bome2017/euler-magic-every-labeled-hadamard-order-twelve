# Independent replay of the five mixed quaternion-octonion certificates (Math_Transfer_Certificates/mixed_certificates.json).
# Own code: exact rational conjugator, exact forms over Q, exact gradient rank and tangent kernel over Q, exact distinctness
# of restricted cell-square derivatives over Q, exact determinant polynomial over Q (Bareiss interpolation), and Macaulay
# ranks of the partials modulo 31 and 101 with SymPy's DomainMatrix (not the archive's NumPy elimination).
import json, itertools, sys
from fractions import Fraction as Fr
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from sympy import GF, QQ
cert=json.load(open('/home/user/tc/A29/src/Math_Transfer_Certificates/mixed_certificates.json'))
misses=[json.loads(l) for l in open('misses.jsonl')]
# --- Cayley-Dickson, own implementation: (a,b)(c,d) = (ac - conj(d) b, d a + b conj(c))
def conj(x): return [x[0]]+[-t for t in x[1:]]
def mul(x,y):
    if len(x)==1: return [x[0]*y[0]]
    h=len(x)//2; a,b,c,d=x[:h],x[h:],y[:h],y[h:]
    l=[s-t for s,t in zip(mul(a,c),mul(conj(d),b))]; r=[s+t for s,t in zip(mul(d,a),mul(b,conj(c)))]
    return l+r
def Lmats(m):
    E=[[1 if i==j else 0 for i in range(m)] for j in range(m)]
    return [[[mul(E[b],E[j])[i] for j in range(m)] for i in range(m)] for b in range(m)]   # (L_b)_{ij} = (e_b e_j)_i
L4,L8=Lmats(4),Lmats(8)
for L,m in ((L4,4),(L8,8)):   # norm composition: L_b L_c^T + L_c L_b^T = 2 delta I
    for b in range(m):
        for c in range(m):
            P=[[sum(L[b][i][k]*L[c][j][k]+L[c][i][k]*L[b][j][k] for k in range(m)) for j in range(m)] for i in range(m)]
            assert P==[[2*(b==c)*(i==j) for j in range(m)] for i in range(m)]
def matmul(A,B): return [[sum(A[i][k]*B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]
def T(A): return [list(r) for r in zip(*A)]
def bareiss_det(M):
    A=[r[:] for r in M]; n=len(A); sign=1; prev=Fr(1)
    for k in range(n-1):
        if A[k][k]==0:
            for i in range(k+1,n):
                if A[i][k]!=0: A[k],A[i]=A[i],A[k]; sign=-sign; break
            else: return Fr(0)
        for i in range(k+1,n):
            for j in range(k+1,n): A[i][j]=(A[i][j]*A[k][k]-A[i][k]*A[k][j])/prev
        prev=A[k][k]
    return sign*A[n-1][n-1]
out=[]
for rec in cert:
    tag=rec['tag']; H=rec['H']; sig=rec['sigma']; n=len(H)
    assert matmul(H,T(H))==[[n*(i==j) for j in range(n)] for i in range(n)]
    assert sorted(sig)==list(range(n)) and all(sig[sig[i]]==i and sig[i]!=i for i in range(n))
    src=None
    if n==12:
        src=[m['t'] for m in misses if [[1 if c=='+' else -1 for c in r] for r in m['H']]==H and m['sig']==sig]
    # exact rational conjugator
    C=[[Fr(int(i==j)) for j in range(n)] for i in range(n)]
    for v in rec['reflection_vectors']:
        nv=sum(x*x for x in v); assert nv%31!=0
        R=[[Fr(int(i==j))-Fr(2*v[i]*v[j],nv) for j in range(n)] for i in range(n)]
        C=matmul(C,R)
    assert matmul(C,T(C))==[[Fr(int(i==j)) for j in range(n)] for i in range(n)]
    gens=[]
    for b in range(12):
        B=[[0]*n for _ in range(n)]
        if b<4:
            for i in range(4):
                for j in range(4): B[i][j]=L4[b][i][j]
        else:
            for s in range(4,n,8):
                for i in range(8):
                    for j in range(8): B[s+i][s+j]=L8[b-4][i][j]
        gens.append(matmul(matmul(matmul(C,B),T(C)),H))
    # base q=e0, u=e0 gives H
    base=[[gens[0][i][j]+gens[4][i][j] for j in range(n)] for i in range(n)]
    assert base==[[Fr(H[i][j]) for j in range(n)] for i in range(n)]
    Dm=[[gens[b][i][i] for b in range(12)] for i in range(n)]; Am=[[gens[b][i][sig[i]] for b in range(12)] for i in range(n)]
    Eq=[[Fr(int(i==j and i<4)) for j in range(12)] for i in range(12)]
    M0=[[Fr((1 if i<4 else -1)*(i==j)) for j in range(12)] for i in range(12)]
    MD=[[matmul(T(Dm),Dm)[i][j]-n*Eq[i][j] for j in range(12)] for i in range(12)]
    MA=[[matmul(T(Am),Am)[i][j]-n*Eq[i][j] for j in range(12)] for i in range(12)]
    forms=[M0,MD,MA]
    # agreement with the archived modular forms
    agree=all(((f[i][j].numerator*pow(f[i][j].denominator,-1,31))-g[i][j])%31==0 for f,g in zip(forms,rec['forms']) for i in range(12) for j in range(12))
    e=[Fr(int(i in (0,4))) for i in range(12)]
    assert all(sum(e[i]*f[i][j]*e[j] for i in range(12) for j in range(12))==0 for f in forms)
    G=sp.Matrix([[2*sum(f[i][j]*e[j] for j in range(12)) for i in range(12)] for f in forms])
    grank=G.rank(); K=G.nullspace(); tdim=len(K)
    Kmat=sp.Matrix.hstack(*K)
    rows=set()
    for i in range(n):
        for j in range(n):
            vec=sp.Matrix([[2*H[i][j]*gens[b][i][j] for b in range(12)]])*Kmat
            rows.add(tuple(vec))
    distinct=len(rows)
    # exact determinant polynomial over Q by interpolation on a 13x13 grid (a=1), then homogenize
    bb,cc=sp.symbols('b c')
    grid={}
    for x in range(13):
        for y in range(13):
            grid[(x,y)]=bareiss_det([[M0[i][j]+x*MD[i][j]+y*MA[i][j] for j in range(12)] for i in range(12)])
    poly=sp.interpolate([((x,y),0) for x,y in []],bb) if False else None
    # bivariate Lagrange via tensor Vandermonde solve
    V=sp.Matrix(13,13,lambda i,j: sp.Integer(i)**j); Vi=V.inv()
    Gm=sp.Matrix(13,13,lambda i,j: sp.Rational(grid[(i,j)].numerator,grid[(i,j)].denominator))
    Cf=Vi*Gm*Vi.T
    assert all(Cf[i,j]==0 for i in range(13) for j in range(13) if i+j>12)
    a=sp.Symbol('a'); d=sp.expand(sum(Cf[i,j]*a**(12-i-j)*bb**i*cc**j for i in range(13) for j in range(13) if i+j<=12))
    # independent check at a=0 points
    for y in range(3):
        val=bareiss_det([[MD[i][j]+y*MA[i][j] for j in range(12)] for i in range(12)])
        assert d.subs({a:0,bb:1,cc:y})==sp.Rational(val.numerator,val.denominator)
    parts=[sp.Poly(sp.diff(d,s),a,bb,cc) for s in (a,bb,cc)]
    mons=[(i,j,31-i-j) for i in range(32) for j in range(32-i)]; ix={m:k for k,m in enumerate(mons)}
    mult=[(i,j,20-i-j) for i in range(21) for j in range(21-i)]
    mac={}
    for p in (31,101):
        rowsM=[]
        ok=True
        for P in parts:
            terms=P.terms()
            for m in mult:
                r=[0]*len(mons)
                for mon,cf in terms:
                    cf=sp.Rational(cf); 
                    if cf.q%p==0: ok=False
                    r[ix[tuple(x+y for x,y in zip(m,mon))]]=(int(cf.p)*pow(int(cf.q),-1,p))%p
                rowsM.append(r)
        dm=DomainMatrix([[GF(p)(x) for x in r] for r in rowsM],(len(rowsM),len(mons)),GF(p))
        mac[p]=(dm.rank(),ok)
    res=dict(tag=tag,n=n,source_t=src,forms_agree_mod31=agree,gradient_rank=int(grank),tangent_dim=tdim,distinct=distinct,cells=n*n,
             det_terms=len(sp.Poly(d,a,bb,cc).terms()),macaulay_rank_mod31=mac[31][0],macaulay_rank_mod101=mac[101][0],
             denominators_units=(mac[31][1],mac[101][1]),archived=dict(gradient_rank=rec['gradient_rank'],distinct=rec['distinct'],tangent_dim=rec['tangent_dim'],macaulay=rec['macaulay_rank']))
    print(json.dumps(res),flush=True); out.append(res)
json.dump(out,open('indep_result.json','w'),indent=1)
