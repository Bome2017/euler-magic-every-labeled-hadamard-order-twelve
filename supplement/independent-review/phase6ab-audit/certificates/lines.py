"""Audit finite-line tests with fixed projections, independent polynomial arithmetic.
No random choice of frame or labeling. The 608 entries are the existing index."""
from pathlib import Path
import sys,os,random,tempfile,hashlib
here=Path(__file__).resolve().parent
sys.path[:0]=[str(here), str(here.parent/'obstructions')]
import classify as c
import upstream
import sympy as S
import numpy as np
p=1000003
if not __debug__:raise SystemExit('enable assertions')
x=S.Symbol('x')

def char(B):
    # Characteristic polynomials via Newton identities, batched.
    # p>9, so each division is by a unit. No determinant interpolation.
    assert B.shape[1:]==(9,9)
    power=B
    traces=[None]
    out=[np.ones(len(B),dtype=np.int64)]
    for j in range(1,10):
        traces.append(power.trace(axis1=1,axis2=2)%p)
        v=sum(out[j-i]*traces[i] for i in range(1,j+1))%p
        out.append((-pow(j,-1,p)*v)%p)
        power=(power@B)%p
    return np.column_stack(out)

def unit_gcd(polys):
    if not len(polys):return False
    g=S.Poly(0,x,modulus=p)
    for coeff in polys:
        g=g.gcd(S.Poly.from_list(list(map(int,coeff)),x,modulus=p))
    return not g.is_zero and g.degree()==0

def rows():
    records=np.loadtxt(here.parent/'obstructions/index.txt',dtype=np.int64)
    assert records.shape==(608,17)
    u=records[:,1:13]
    D=c.form(u)
    A=c.form(np.take_along_axis(u,c.S[records[:,0]],axis=1))
    return records,D,A

def check():
    records,D,A=rows()
    G=c.G
    assert np.array_equal(G@G,np.eye(12,dtype=np.int64))
    # Use A0, B0 with invertible A0 G B0. The polynomial det(A0 (D+43A+tG) B0)
    # is a nonzero constant times the charpoly of -(A0 G B0)^(-1) A0 (D+43A) B0.
    rng=random.Random(33)
    R=D+43*A
    polys=[]
    for i in range(2):
        L=np.array([rng.randrange(p) for _ in range(108)],dtype=np.int64).reshape(9,12)
        J=np.array([rng.randrange(p) for _ in range(108)],dtype=np.int64).reshape(12,9)
        W=L@G@J%p
        inv=np.array(S.Matrix(W.tolist()).inv_mod(p).tolist(),dtype=np.int64)
        assert np.array_equal(W@inv%p,np.eye(9,dtype=np.int64))
        B=((-inv@L%p)@R%p)@J%p
        h=char(B)
        for j in (0,607):
            assert np.array_equal(h[j],np.array([int(a)%p for a in S.Matrix(B[j].tolist()).charpoly().all_coeffs()]))
        polys.append(h)
    positive=np.array([unit_gcd(pair) for pair in zip(*polys)])
    assert np.array_equal(positive,records[:,-1])
    for h in polys:
        v=0
        for a in h.T:v=(352*v+a)%p
        assert not v[~positive].any()
    print('two fixed projections, line D+43A+tG, rank at infinity 12')
    print('finite certificates (triples,rows)',positive.sum(),records[positive,13].sum())
    print('common root 352 (triples,rows)',(~positive).sum(),records[~positive,13].sum())
    print('monic coefficient arrays SHA256',hashlib.sha256(np.array(polys,dtype='<i8').tobytes()).hexdigest())
    assert unit_gcd([[0,0],[7]]) and not unit_gcd([[0,0]]) and not unit_gcd([[1,3],[2,6]])
    return [M%p for M in (G,D[0],A[0])]

def controls():
    # The first indexed triple has an entire line in X8, in particular
    # D+8G has rank <=8. Choose G at infinity. Supply degenerate projections.
    F=check()
    assert S.Matrix((((F[1]+8*F[0]+p//2)%p)-p//2).tolist()).rank()<=8
    with tempfile.TemporaryDirectory() as t:
        upstream.prepare(Path(t))
        cwd=Path.cwd()
        try:
            os.chdir(t);sys.path.insert(0,t)
            import cert2,blockcrit,cert
            cert2.setp()
            def fake(seq):
                it=iter(seq)
                return lambda *a:next(it)
            def degenerate(a,b):return np.ones((a,b),dtype=np.int64)
            cert2.randmat=cert.randmat=degenerate
            old=random.randrange
            try:
                random.randrange=fake([8,1,0,1,0,0])
                assert cert2.x8_on_line_empty(F)
                # Synthetic octonion projection. Its entire line a=0 has rank <=2.
                T=np.eye(12,dtype=np.int64)
                U=[T,np.diag(T[4]),np.diag(T[5])]
                random.randrange=fake([0,1,0,1,0,0])
                assert blockcrit.unet_rank_le6_finite(U,tries=1)
            finally:random.randrange=old
        finally:os.chdir(cwd)
    print('negative controls reproduced both legacy zero-gcd false positives')
    print('strict gcd rejects all-zero projections, accepts zero followed by unit')
if __name__=='__main__':controls()
