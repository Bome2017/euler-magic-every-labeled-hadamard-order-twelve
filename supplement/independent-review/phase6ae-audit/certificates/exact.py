"""Independent integer and rational checks for the frozen seed-3, scalar and escape inputs."""
from pathlib import Path
from collections import Counter
from itertools import combinations
import sys,math,hashlib,lzma,json
import numpy as np
import sympy as S
if not __debug__:raise SystemExit('assertions required')
base=Path(__file__).resolve().parent
src=base.parent/'inputs'
p=1000003
H=np.loadtxt(src/'scripts/A28/h12.txt',dtype=np.int64).reshape(12,12)
sig=np.loadtxt(src/'scripts/A28/sig.txt',dtype=np.int64)
lines=lzma.decompress((src/'previous/exceptions.txt.xz').read_bytes()).decode().splitlines()
I=np.eye(12,dtype=np.int64)
pt=S.Matrix((I[0]+I[4]).tolist())
def mult(n):
    L=np.zeros((n,n,n),dtype=np.int64)
    L[0]=np.eye(n,dtype=np.int64)
    for i in range(1,n):L[i,i,0]=1;L[i,0,i]=-1
    for triple in ('123','145','176','246','257','347','365'):
        if max(map(int,triple))>=n:continue
        for j in range(3):
            a,b,c=map(int,triple[j:]+triple[:j])
            L[a,c,b]=1;L[b,c,a]=-1
    for i,A in enumerate(L):
        for j,B in enumerate(L):
            assert np.array_equal(A@B.T+B@A.T,2*(i==j)*L[0])
    return L
L=np.zeros((12,12,12),dtype=np.int64)
L[:4,:4,:4]=mult(4);L[4:,4:,4:]=mult(8)
def rk(M):return M.to_DM().to_field().rank()
def forms(X,s,C):
    assert np.array_equal(C@C.T,I) and set(C.ravel())<={0,1,-1}
    assert np.array_equal(X@X.T,12*I) and set(X.ravel())=={-1,1}
    assert (s[s]==np.arange(12)).all() and (s!=np.arange(12)).all()
    mats=C@L@C.T@X
    assert np.array_equal(mats[0]+mats[4],X)
    def mark(ind):
        E=mats[:,np.arange(12),ind]
        return E@E.T-12*L[0]
    Z=np.stack([L[0]-L[4],mark(np.arange(12)),mark(s)])
    assert not Z[:,:4,4:].any()
    f=[S.Matrix(m.tolist()) for m in Z]
    Q=S.Matrix.hstack(*(M*pt for M in f))
    assert rk(Q)==3 and Q.T*pt==S.zeros(3,1)
    T=S.Matrix.hstack(*Q.T.nullspace())
    R=[T.T*M*T for M in f]
    assert rk(S.Matrix.hstack(*(X.reshape(81,1) for X in R)))==3
    assert rk(R[0])>=6
    return f,Q,T,R,hashlib.sha256((Z%p).astype('<i8').tobytes()).hexdigest()
def labelled(r):
    s,*pi=map(int,lines[r['row']].split())
    if 'Pm' in r:assert (r['s'],r['Pm'])==(s,pi)
    if 'C' in r:C=(np.array(r['C'],dtype=np.int64)+p//2)%p-p//2
    else:
        idx=np.array(r['signed_images'])
        assert sorted(abs(idx))==list(range(1,13))
        C=I[:,abs(idx)-1]*np.sign(idx)
        if r['kind']=='block':assert not C[:4,4:].any()
    return forms(H[:,pi],sig[s],C)

def line_matrices(F):return (F[1]+8*F[0],F[2]+8*F[0])
def generic_rank(X,Y):
    # For a matrix of size m, each minor has degree <=m on the binary line.
    g=max(rk(X+i*Y) for i in range(X.rows+1))
    return g
x,t=S.symbols('x t')
def r2_section(R):
    # An exact disjoint line via actual 3-minors rather than projected minors.
    # Use G at infinity. Test a finite list of fixed principal submatrices first.
    X,Y=line_matrices(R)
    G=R[0];Z=X-28*Y
    if rk(Z)<=2:return False
    g=None
    for ix in combinations(range(9),3):
        k=Z.extract(ix,ix)+t*G.extract(ix,ix)
        f=S.Poly(k.det(),t,domain=S.QQ)
        if f.is_zero:continue
        g=f if g is None else g.gcd(f)
        if g.degree()==0:return True
    # Principal minors alone may miss the rank (archived row 66325).
    for ix in combinations(range(9),3):
        for jx in combinations(range(9),3):
            if ix==jx:continue
            f=S.Poly((Z.extract(ix,jx)+t*G.extract(ix,jx)).det(),t,domain=S.QQ)
            if f.is_zero:continue
            g=f if g is None else g.gcd(f)
            if g.degree()==0:return True
    return False

def joint(F,T,R):
    # Independent test for B. A section through G, or an actual joint line.
    G=F[0];D,A=line_matrices(F)
    W=D-28*A
    f=S.Poly((G*W).charpoly(x).as_expr(),x,domain=S.QQ)
    for _ in range(3):f=f.gcd(f.diff(x))
    if f.degree()==0:return 'finite',None,None
    z=-f.nth(f.degree()-1)/f.degree()
    assert f.monic()==S.Poly((x-z)**f.degree(),x,domain=S.QQ)
    K=W-z*G
    if rk(K)>8 or rk(T.T*K*T)>4:return 'finite',None,None
    # Separately prove containment on the line a=8(b+c).
    r=generic_rank(D,A)
    s=generic_rank(*line_matrices(R))
    assert r<=8 and s<=4
    return 'line',r,s

def spectrum(F):
    M,N=[m[4:,4:] for m in F[1:]]
    f=S.Poly((M+t*N).charpoly(x).as_expr(),x,t,domain=S.QQ)
    g=f.gcd(f.diff(x))
    assert not g.is_zero
    return g.degree(x)>0

def lifted(F,Q,root):
    # A rational representative of an actual successful captured modular root.
    w=S.Matrix(root)
    assert all(x%p==0 for x in Q.T*w)
    idx=next(J for J in combinations(range(12),3) if Q.T[:,J].det()%p)
    C=Q.T[:,idx];h=C.adjugate()*(Q.T*w)
    v=w*C.det()
    for j,i in enumerate(idx):v[i]-=h[j]
    v=v/math.gcd(*map(int,v))
    assert Q.T*v==S.zeros(3,1)
    values=[(v.T*M*v)[0] for M in F]
    j=next(i for i,x in enumerate(values) if x)
    Hs=[values[j]*F[i]-values[i]*F[j] for i in range(3) if i!=j]
    B=S.Matrix.hstack(*(M*u for M in Hs for u in (pt,v))).T
    assert rk(B)==4 and rk(B.col_join((F[j]*pt).T))==5
    U=S.Matrix.hstack(*B.nullspace())
    assert U.cols==8 and rk(S.Matrix.hstack(*[(U.T*M*U).reshape(64,1) for M in Hs]))==2
    return list(map(int,v))

def seed3():
    root=src/'logs/A35'
    rows=[json.loads(s) for s in (root/'hunt2C/seed3.log').read_text().splitlines()[1:]]
    prelim=[json.loads(s) for s in (root/'exact22_s3.log').read_text().splitlines()]
    assert len(rows)==107 and len(prelim)==36
    tally=Counter();ranks=Counter();out=[]
    a,b,c=S.symbols('a b c')
    for i,r in enumerate(rows):
        F,Q,T,R,_=labelled(r)
        assert r['o']['g3'] and not r['o']['comp']
        assert spectrum(F)
        j,rf,rs=joint(F,T,R)
        assert (j=='finite')==r['o']['Bfin']
        finite=r2_section(R)
        if not finite:
            assert j=='line' and rs==2
            D,A=line_matrices(F)
            assert D[:4,:]==A[:4,:]==S.zeros(4,12)
        if j=='line':
            rec=prelim.pop(0)
            assert (rec['row'],rec['direct'])==(r['row'],r['direct'])
            assert rec['generic_restricted_rank']==rk(3*R[0]-7*R[1]+11*R[2])==8
            for k,exponent in [(3,max(0,3-rs)),(5,5-rs)]:
                poly=S.Poly(S.sympify(rec['gcd'+str(k)],locals={'a':a,'b':b,'c':c}),a,b,c,domain=S.QQ)
                assert not poly.is_zero
                expected=S.Poly((a-8*b-8*c)**exponent,a,b,c,domain=S.QQ)
                assert poly.monic()==expected
            ranks[rf,rs]+=1
        assert r['direct'] in (0,10)
        tally[j,finite,r['direct']]+=1
        out.append(dict(index=i,row=r['row'],B=j,R2='finite' if finite else 'line',
                        generic_full_rank_on_B_line=rf,generic_restriction_on_B_line=rs,
                        direct_in_archive=r['direct'],delta_zero=True))
    assert not prelim
    print('PASS seed 3, all 107 g3, noncompression and discriminant identities')
    print('B, R2 finite, archived direct',sorted(tally.items()))
    print('joint line (full, restricted) generic ranks',sorted(ranks.items()))
    return out
def scalar():
    fixtures=json.loads((src/'scripts/A34/codex/scalar_inputs.json').read_text())
    assert len(fixtures)==5
    for r in fixtures:
        F,Q,T,R,_=forms(np.array(r['H']),np.array(r['sig']),np.array(r['C']))
        assert r2_section(R)
    print('PASS five scalar R2 finite')
def escape():
    rows=[json.loads(s) for s in (base/'escape.jsonl').read_text().splitlines()]
    assert len(rows)==384
    groups=Counter()
    for r in rows:
        F,Q,T,R,h=labelled(r)
        assert h==r['forms_sha256']
        assert r2_section(R)
        b,c=r['bc']
        f=(b*F[1][4:,4:]+c*F[2][4:,4:]).charpoly()
        assert f.gcd(f.diff(f.gen)).degree()==0
        lifted(F,Q,r['v'])
        groups[r['row'],r['kind']]+=1
    assert len(groups)==32 and set(groups.values())=={12}
    print('PASS 384/384 captured placements: independent g3, noncompression, R2 finite, simple spectrum and rational root')
if __name__=='__main__':
    data=seed3();scalar();escape()
    buf=''.join(json.dumps(r,sort_keys=True,separators=(',',':'))+'\n' for r in data).encode()
    path=base/'seed3.jsonl'
    if sys.argv[1:]==['--initialize'] and not path.exists():path.write_bytes(buf)
    assert buf==path.read_bytes()
    print('PASS seed3.jsonl',hashlib.sha256(buf).hexdigest())
