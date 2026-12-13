"""Independent identity-frame classification. Reads the pinned exception list only."""
from pathlib import Path
from hashlib import sha256
from collections import Counter,defaultdict
import os,lzma
for var in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS']: os.environ[var]='1'
import numpy as np
import sympy as sp
if not __debug__: raise SystemExit('enable assertions')
here=Path(__file__).resolve().parent
source=here.parent/'inputs'
def readpin(path,digest):
    data=(source/path).read_bytes()
    assert sha256(data).hexdigest()==digest
    return data
def readmat(name,n,digest):
    return np.array(list(map(int,readpin('scripts/A28/'+name,digest).split())),dtype=np.int64).reshape(n,12)
H=readmat('h12.txt',12,'1ab192c11e2b667843223e172dfb2017c8bdb70581c57db6f7c34f34962c47d1')
S=readmat('sig.txt',5,'fa5df948cee855a1664a4cacf04b396a622e39406cd299d116b81205a20293f9')
I=np.eye(12,dtype=np.int64); ids=np.arange(12)
assert np.all(abs(H)==1) and np.array_equal(H@H.T,12*I)
assert np.all(S!=ids) and all(np.array_equal(s[s],ids) for s in S)
P=I[0]+I[4]
G=I.copy();G[4:]*=-1
def mult(m):
    # signed multiplication of basis elements by recursive doubling.
    if m==1:return np.ones((1,1,1),dtype=np.int64)
    half=m//2;U=mult(half);W=np.zeros((m,m,m),dtype=U.dtype)
    for a in range(half):
        sign=1 if a==0 else -1
        for b in range(half):
            W[a,b,:half]=U[a,b]
            W[b,half+a,half:]=U[a,b]
            W[half+b,a,half:]=sign*U[b,a]
            W[half+b,half+a,:half]=-sign*U[a,b]
    return W
B=np.zeros((12,12,12),dtype=np.int64)
B[:4,:4,:4]=mult(4)
B[4:,4:,4:]=mult(8)
B=B.transpose(0,2,1)
assert np.array_equal(B[0]+B[4],I)
for i,A in enumerate(B):
    for j,D in enumerate(B):
        gram=A@D.T
        assert np.array_equal(gram+gram.T,2*B[0 if i<4 else 4]*int(i==j))
V=(B@H).transpose(1,2,0)
def form(idx):
    rows=V[ids,idx,:]
    return rows.transpose(0,2,1)@rows-12*B[0]
def triples():
    packed=readpin('previous/exceptions.txt.xz','ca45eacc86e6190bb5d00ba646de50bedbee749f8f0d82cbdca0470d62bfe3a3')
    lines=lzma.decompress(packed)
    assert sha256(lines).hexdigest()=='6eab731b0473f60f61bc046178a2ea293d1281da1a1280e29fe142c63f8c4b07'
    data=np.array([list(map(int,x.split())) for x in lines.splitlines()],dtype=np.int64)
    assert data.shape==(126784,13) and len(set(map(bytes,data)))==len(data)
    assert 0<=data[:,0].min()<=data[:,0].max()<5 and np.all(np.sort(data[:,1:])==ids)
    counts=Counter();rows=defaultdict(list)
    for off in range(0,len(data),2048):
        batch=data[off:off+2048]
        u,s=batch[:,1:],S[batch[:,0]]
        D,A=form(u),form(np.take_along_axis(u,s,axis=1))
        d,a=D@P,A@P
        assert np.all(d@P==0) and np.all(a@P==0)
        assert np.all(d[:,0]==-8) and np.all(a[:,0]==-8)
        d+=8*(G@P);a+=8*(G@P)
        assert np.all(d[:,[0,4]]==0) and np.all(a[:,[0,4]]==0)
        x,y,z=(arr.sum(axis=1) for arr in (d*d,d*a,a*a))
        assert np.all(z*x>=y*y)
        ranks=1+((x+z)>0).astype(int)+(z*x>y*y)
        counts.update(map(tuple,np.column_stack((batch[:,0],ranks)).tolist()))
        for j in np.flatnonzero(ranks==3):
            # Both symmetric matrices, exactly, all entries in [-8,8].
            pair=np.stack([D[j],A[j]])
            assert abs(pair).max()<=8
            rows[pair.astype('int8').tobytes()].append(off+int(j))
    print('gradient ranks by orbit (1,2,3)',[tuple(counts[i,r] for r in (1,2,3)) for i in range(5)])
    totals=[sum(counts[i,j] for i in range(5)) for j in (1,2,3)]
    assert totals==[144,124168,2472] and len(rows)==608
    print('gradient rank totals',totals,'distinct full-rank triples',len(rows),flush=True)
    return [(np.frombuffer(key,dtype='int8').reshape(2,12,12).astype(np.int64),rows[key]) for key in sorted(rows)]

def compress(D,A):
    forms=[sp.Matrix(M.tolist()) for M in (G,D,A)]
    g=sp.Matrix.vstack(*[(F*sp.Matrix(P.tolist())).T for F in forms])
    assert g.rank()==3
    tang=sp.Matrix.hstack(*g.nullspace())
    assert tang.cols==9 and g*tang==sp.zeros(3,9)
    compressed=sp.Matrix.hstack(*[(tang.T*F*tang).reshape(81,1) for F in forms])
    relations=compressed.nullspace()
    if not relations:
        return (0,0,0),0
    assert len(relations)==1
    z=relations[0]
    z=z*sp.ilcm(*(x.q for x in z))
    c=tuple(map(int,z))
    if next(v for v in c if v)<0:c=tuple(-a for a in c)
    K=sum((v*F for v,F in zip(c,forms)),sp.zeros(12))
    assert K!=sp.zeros(12) and tang.T*K*tang==sp.zeros(9)
    return c,K.rank()
def line(D,A):
    M=D+8*G;N=A+8*G
    # Establish an empty line section from characteristic-zero multiplicities.
    X=sp.Matrix((G@(D+43*A)).tolist())
    h=X.charpoly()
    k=sp.Poly(h.as_expr(),*h.gens)
    for i in range(3):k=sp.gcd(k,k.diff())
    if k.degree()==0:return 0
    # Failure to certify emptiness proves nothing alone. Check a different line
    # for containment, by vanishing degree-nine minors in ten directions.
    ranks=[]
    for b,c in [(0,1)]+[(1,i) for i in range(9)]:
        r=sp.Matrix((b*M+c*N).tolist()).rank()
        assert r<=8
        ranks.append(r)
    return max(ranks)
def main():
    lines=lzma.decompress((source/'previous/exceptions.txt.xz').read_bytes()).decode().splitlines()
    counts=Counter();weights=Counter()
    table=[]
    for (D,A),rows in triples():
        rel,r=compress(D,A)
        upper=line(D,A)
        if not r:assert 1<=upper<=4
        else:assert r in (2,4)
        key=(rel,r,upper)
        counts[key]+=1;weights[key]+=len(rows)
        table.append(f'{lines[rows[0]]} {len(rows)} {int(r>0)} {r} {int(not upper)}')
    print('exact classification: compression coefficients (G,D,A), rank, line max (0 indicates finite), triples, rows')
    for key,n in sorted(counts.items()):print(*key,n,weights[key])
    print('totals: compressed finite, compressed curve, uncompressed finite, uncompressed curve')
    pairs=[(True,False),(True,True),(False,False),(False,True)]
    totals=[sum(n for (_,r,t),n in weights.items() if (bool(r),bool(t))==pair) for pair in pairs]
    distinct=[sum(n for (_,r,t),n in counts.items() if (bool(r),bool(t))==pair) for pair in pairs]
    assert totals==[904,1552,0,16] and distinct==[412,194,0,2]
    print('triples',distinct,'rows',totals)
    text='\n'.join(table)+'\n'
    assert text.encode()==(here/'index.txt').read_bytes()
    print('index sha256',sha256(text.encode()).hexdigest())
if __name__=='__main__':main()
