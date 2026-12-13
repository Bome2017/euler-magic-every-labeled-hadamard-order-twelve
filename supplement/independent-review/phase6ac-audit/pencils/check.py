"""Standalone certificate verifier. Only Python integers and the standard library.
The assignment of source rows to matrices is reconstructed separately by exact.py."""
import json,csv
from pathlib import Path
from collections import Counter
from hashlib import sha256
if not __debug__:raise SystemExit('enable assertions')
base=Path(__file__).resolve().parent
p=1000003
assert all(p%i for i in range(2,1001))
I=[[int(i==j) for j in range(8)] for i in range(8)]
def tr(M):return [list(z) for z in zip(*M)]
def mul(A,B):
    C=tr(B)
    return [[sum(x*y for x,y in zip(r,s)) for s in C] for r in A]
def plus(A,B,t=1):return [[x+t*y for x,y in zip(r,s)] for r,s in zip(A,B)]
def vec(M):return [v for r in M for v in r]
def rankp(A):
    B=[[x%p for x in r] for r in A]
    n=len(B[0]);row=0
    for j in range(n):
        i=next((i for i in range(row,len(B)) if B[i][j]),None)
        if i is None:continue
        B[i],B[row]=B[row],B[i]
        u=B[row]
        inv=pow(u[j],-1,p)
        for i in range(row+1,len(B)):
            v=B[i]
            if v[j]:
                c=inv*v[j]%p
                for z in range(j,n):v[z]=(v[z]-c*u[z])%p
        row+=1
    return row

def discr(M):
    # Frobenius Gram matrix of I,M,...,M^7. Its determinant equals the
    # discriminant by orthogonal diagonalization and Vandermonde.
    power=[I]
    for j in range(7):power.append(mul(power[-1],M))
    B=[vec(T) for T in power]
    G=mul(B,tr(B))
    # Positive semidefinite. A zero leading minor means dependence already.
    den=1
    for j in range(8):
        u=G[j][j]
        if not u:return 0,8-j
        assert u>0
        for k in range(j+1,8):
            for l in range(j+1,8):
                q,r=divmod(G[k][l]*u-G[k][j]*G[j][l],den)
                assert not r
                G[k][l]=q
        den=u
    return den,0

def centralizer(D,A,L,a,b):
    # Each row expresses the (i,j) entry of XM-MX.
    rows=[]
    for M in (D,A):
        for i in range(8):
            for j in range(8):
                row=[0]*64
                for k in range(8):
                    row[i*8+k]+=M[k][j]
                    row[k*8+j]-=M[i][k]
                rows.append(row)
    assert len(L)==a+b==64-rankp(rows)==rankp(L)
    sym=[];skew=[]
    for v in L:
        assert len(v)==64 and all(type(y) is int for y in v)
        X=[v[i:i+8] for i in range(0,64,8)]
        assert all(mul(X,B)==mul(B,X) for B in (D,A))
        sym.append(vec(plus(X,tr(X))))
        skew.append(vec(plus(X,tr(X),-1)))
    assert rankp(sym)==a and rankp(skew)==b

def load(file):return [json.loads(r) for r in (base/file).read_text().splitlines()]
def verify():
    C=load('pencils.jsonl');K=load('kernels.jsonl')
    assert len(C)==len(K)==121
    nzero=nunit=0
    for i,(r,k) in enumerate(zip(C,K)):
        assert r['id']==k['id']==i
        D,A=r['DA']
        for M in (D,A):
            assert len(M)==8 and all(len(row)==8 for row in M)
            assert tr(M)==M and all(type(x) is int for x in vec(M))
        a,b=r['common_symmetric'],r['common_skew']
        centralizer(D,A,k['kernel_rows'],a,b)
        assert mul(D,A)!=mul(A,D)
        if r['simple_t'] is None:
            assert a>=2 and len(r['gcd_degrees'])==57
            for t,d in zip(range(-28,29),r['gcd_degrees']):
                assert d>0 and discr(plus(D,A,t))==(0,d)
                nzero+=1
        else:
            det,d=discr(plus(D,A,r['simple_t']))
            assert det>0 and d==0
            nunit+=1
    assert (nzero,nunit)==(1311,98)
    weighted=Counter();order=sha256();last=0
    for row in csv.DictReader((base/'rows.tsv').read_text().splitlines(),delimiter='\t'):
        n=int(row['source_line'])
        assert last<n<=126784
        last=n
        r=C[int(row['pencil_id'])]
        zero=r['simple_t'] is None
        assert int(row['delta_zero'])==zero
        weighted[int(row['compressed']),zero]+=1
        pair=r['DA'][::-1] if int(row['swapped']) else r['DA']
        order.update(bytes(x%256 for M in pair for x in vec(M))+bytes([not zero]))
    assert order.hexdigest()=='48da08a0902264ec63f0364fae4b411ec867ebfbae45d67d2dd7bc401be3c81d'
    assert weighted=={(1,False):2032,(1,True):424,(0,True):16}
    print('PASS integer trace-Gram discriminants, zeros',nzero,'positive',nunit)
    print('PASS 121 exact commutant bases and symmetric/skew dimensions')
    print('PASS ordered stream and 2472 weighted statuses')
if __name__=='__main__':verify()
