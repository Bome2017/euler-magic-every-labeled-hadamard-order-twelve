"""Independent characteristic-zero audit of the archived hunt2B misses and scalar controls."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from recover import *
from collections import Counter
import sympy as S
from itertools import combinations
import math
if not __debug__:raise SystemExit('enable assertions')
pt=S.Matrix(P.tolist())
x,t=S.symbols('x t')
def rk(M):return M.to_DM().to_field().rank()
def tangent(F):
    G,D,A=[S.Matrix(z.tolist()) for z in F]
    D+=8*G;A+=8*G
    Q=S.Matrix.hstack(*(K*pt for K in (G,D,A)))
    assert rk(Q)==3 and Q.T*pt==S.zeros(3,1)
    T=S.Matrix.hstack(*Q.T.nullspace())
    assert T.cols==9 and Q.T*T==S.zeros(3,9)
    dim=rk(S.Matrix.hstack(*[(T.T*M*T).reshape(81,1) for M in (G,D,A)]))
    return G,D,A,Q,T,dim
def primitive(v):
    d=math.gcd(*map(int,v))
    assert d
    return v/d
def witness(G,D,A,Q,v):
    # Exact lift of the free coordinates of the first successful modular root.
    # Pivot and child basis are recomputed over Q, independently of the driver.
    w=S.Matrix(v);assert all(y%p==0 for y in Q.T*w)
    idx=next(J for J in combinations(range(12),3) if Q.T[:,J].det()%p)
    C=Q.T[:,idx]
    correction=C.adjugate()*(Q.T*w)
    v=C.det()*w
    for i,j in enumerate(idx):v[j]-=correction[i]
    v=primitive(v)
    assert Q.T*v==S.zeros(3,1)
    mats=[G,D,A]
    values=[(v.T*K*v)[0] for K in mats]
    j=next(i for i,y in enumerate(values) if y)
    H=[values[j]*mats[i]-values[i]*mats[j] for i in range(3) if i!=j]
    rows=S.Matrix.hstack(*(K*y for K in H for y in (pt,v))).T
    assert rk(rows)==4 and rk(rows.col_join((mats[j]*pt).T))==5
    U=S.Matrix.hstack(*rows.nullspace())
    assert U.cols==8 and rows*U==S.zeros(4,8)
    assert rk(S.Matrix.hstack(*[(U.T*K*U).reshape(64,1) for K in H]))==2
    return list(map(int,v))

def rank_loci(G,D,A,Q,T):
    # Section of the parameter plane by <G,D-28A>. G is invertible.
    # A corank >=4 implies multiplicity >=4 for a root of h.
    W=D-28*A
    f=S.Poly((G*W).charpoly(x).as_expr(),x)
    for _ in range(3):f=f.gcd(f.diff(x))
    if f.degree()==0:
        return dict(X8_finite=True,B_finite=True,h3='1')
    # All candidates on this section are supported at a single rational point.
    root=-f.nth(f.degree()-1)/f.degree()
    assert f.monic()==S.Poly((x-root)**f.degree(),x,domain=S.QQ)
    m=-root/27
    H,J=D-m*G,A-m*G
    K=H-28*J
    assert K==W-root*G
    r=rk(K);s=rk(T.T*K*T);ell=r+3-rk(K.row_join(Q))
    assert r<=8 and 1<=ell<=3 and s<=r-ell-1
    # Exhibit the whole line bH+cJ. Each (r+1)-minor has degree <=9.
    # Check that the displayed ranks are generic by bounding every larger rank.
    assert rk(S.Matrix.hstack(H.reshape(144,1),J.reshape(144,1)))==2
    for L in [J]+[H+i*J for i in range(9)]:
        assert rk(L)<=r and rk(T.T*L*T)<=s
    # If s>4, the original section misses B. If s<=4, the line lies in B.
    out=dict(X8_finite=False,B_finite=bool(s>4),h3=str(S.factor(f.as_expr())),
             shift=int(m),generic_rank=r,generic_restricted_rank=s,
             qrank_at_section=rk(K[:4,:4]),urank_at_section=rk(K[4:,4:]),lambda_dim_at_section=ell)
    assert out['shift']==m
    return out
def spectral(F):
    M,N=[S.Matrix(C[4:,4:].tolist()) for C in F[1:]]
    # Monic in x, so a common factor has positive x-degree over Q(t).
    chi=S.Poly((M+t*N).charpoly(x).as_expr(),x,t,domain=S.QQ)
    g=chi.gcd(chi.diff(x))
    assert not g.is_zero and chi.degree(x)==8
    if g.degree(x)>0:
        assert chi.rem(g).is_zero and chi.diff(x).rem(g).is_zero
        return dict(delta_zero=True,common_factor=str(S.factor(g.as_expr())))
    for i in range(-28,29):
        f=(M+i*N).charpoly()
        if f.gcd(f.diff(f.gen)).degree()==0:
            return dict(delta_zero=False,simple_t=i)
    raise AssertionError('nonzero discriminant requires a simple direction')
def main():
    ledger=[];cases=Counter();special=Counter();proofs=Counter()
    for i,rec in enumerate(records()):
        f,z=reconstruct(rec)
        G,D,A,Q,T,dim=tangent(f)
        geo=rank_loci(G,D,A,Q,T)
        spec=spectral(f)
        flags=rec['flags']
        assert spec['delta_zero']
        comp=dim<3
        assert flags['comp']==comp and flags['g3']
        assert flags['Bfin']==geo['B_finite'] and flags['X8fin']==geo['X8_finite']
        assert flags['applies']==(not comp and geo['B_finite'])
        success=bool(rec['hits'])
        item=dict(index=i,row=rec['row'],slot=rec['slot'],compressed=bool(comp),
                  success=success,restriction_dimension=dim,**geo,**spec)
        if success:
            assert rec['hits']==10 and not comp
            v=witness(G,D,A,Q,rec['probe']['v'])
            item['exact_success_v']=v
        cases[comp,geo['B_finite'],geo['X8_finite'],success]+=1
        if not comp and geo['B_finite'] and not geo['X8_finite']:
            assert success
            special[geo['shift'],geo['qrank_at_section'],geo['urank_at_section'],
                    geo['generic_restricted_rank'],geo['lambda_dim_at_section']]+=1
        if not geo['B_finite'] and not comp:
            proofs[geo['generic_rank'],geo['generic_restricted_rank'],success]+=1
        ledger.append(item)
    assert sum(special.values())==17 and sum(proofs.values())==38
    assert sum(r['success'] for r in ledger)==111
    print('130 geometric discriminant identities, 111 exact rational successes')
    print('(compression, finite B, finite X8, success)',sorted(cases.items()))
    print('17 (shift, q rank, u rank, restricted rank, Lambda at section)',sorted(special.items()))
    print('38 (rank, restricted rank, success)',sorted(proofs.items()))
    source=src/'scripts/A34/codex/scalar_inputs.json'
    for i,r in enumerate(json.loads(source.read_text())):
        f=forms(np.array(r['H']),np.array(r['sig']),np.array(r['C']))
        G,D,A,Q,T,dim=tangent(f)
        geo=rank_loci(G,D,A,Q,T);spec=spectral(f)
        assert dim==3 and geo['B_finite'] and not geo['X8_finite'] and not spec['delta_zero']
        print('scalar fixture',i,'rank',geo['generic_rank'],'restriction',geo['generic_restricted_rank'],'simple t',spec['simple_t'])
    data=''.join(json.dumps(item,sort_keys=True,separators=(',',':'))+'\n' for item in ledger).encode()
    path=base/'geometry.jsonl'
    if sys.argv[1:]==['--initialize'] and not path.exists():path.write_bytes(data)
    assert data==path.read_bytes()
    print('PASS geometry ledger',hashlib.sha256(data).hexdigest())
if __name__=='__main__':main()
