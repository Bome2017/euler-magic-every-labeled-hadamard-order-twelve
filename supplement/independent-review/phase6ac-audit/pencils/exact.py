"""Characteristic-zero audit using only the frozen exception file and accepted full-gradient index.
Reconstruct all matrices from signed Fano products. No permutation or frame search."""
from pathlib import Path
from hashlib import sha256
from collections import Counter,defaultdict
from functools import reduce
import sys,os,lzma,math,json,io
for k in ('OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
import numpy as np
import sympy as S
if not __debug__:raise SystemExit('assertions required')
here=Path(__file__).resolve().parent
inputs=here.parent/'inputs'
P=1000003
def pin(f,h):
    b=(inputs/f).read_bytes()
    assert sha256(b).hexdigest()==h
    return b
def make(n):
    I=np.eye(n,dtype=np.int64)
    L=np.zeros((n,n,n),dtype=np.int64)
    L[0]=I
    for i in range(1,n):L[i,i,0]=1;L[i,0,i]=-1
    for line in ('123','145','176','246','257','347','365'):
        if max(map(int,line))>=n:continue
        for j in range(3):
            a,b,c=map(int,line[j:]+line[:j])
            L[a,c,b]=1;L[b,c,a]=-1
    for i,M in enumerate(L):
        for j,N in enumerate(L):
            assert np.array_equal(M@N.T+N@M.T,2*int(i==j)*I)
    return L

def reconstruct():
    H=np.fromstring(pin('scripts/A28/h12.txt','1ab192c11e2b667843223e172dfb2017c8bdb70581c57db6f7c34f34962c47d1'),sep=' ',dtype=np.int64).reshape(12,12)
    sig=np.fromstring(pin('scripts/A28/sig.txt','fa5df948cee855a1664a4cacf04b396a622e39406cd299d116b81205a20293f9'),sep=' ',dtype=np.int64).reshape(5,12)
    ids=np.arange(12);I=np.eye(12,dtype=np.int64)
    assert np.all(abs(H)==1) and np.array_equal(H@H.T,12*I)
    assert all(np.all(s!=ids) and np.array_equal(s[s],ids) for s in sig)
    L=np.zeros((12,12,12),dtype=np.int64)
    L[:4,:4,:4]=make(4)
    L[4:,4:,4:]=make(8)
    V=np.moveaxis(L@H,0,2)
    def keys(data):
        cols=data[:,1:]
        assert np.all(np.sort(cols)==ids) and np.all((data[:,0]>=0)&(data[:,0]<5))
        def form(c):
            design=V[ids,c,:]
            M=design.transpose(0,2,1)@design-12*L[0]
            assert np.all(abs(M)<=8) and np.all(np.diagonal(M[:,4:,4:],axis1=1,axis2=2)==8)
            assert not M[:,:4,4:].any()
            return M
        both=np.stack([form(cols),form(np.take_along_axis(cols,sig[data[:,0]],axis=1))],axis=1)
        return [a.tobytes() for a in both.astype('int8')]
    ix=np.loadtxt(io.BytesIO(pin('previous/index.txt','b7cd6a837036fedc0341f2cd9b1345340240ce18e9709c6deea753bf1b3f1010')),dtype=np.int64)
    assert ix.shape==(608,17)
    accepted=keys(ix[:,:13])
    lookup={key:i for i,key in enumerate(accepted)}
    assert len(lookup)==608
    raw=lzma.decompress(pin('previous/exceptions.txt.xz','ca45eacc86e6190bb5d00ba646de50bedbee749f8f0d82cbdca0470d62bfe3a3'))
    data=np.loadtxt(io.BytesIO(raw),dtype=np.int64)
    assert data.shape==(126784,13)
    ids_by_row=[]
    for i in range(0,len(data),2048):
        for j,key in enumerate(keys(data[i:i+2048]),i+1):
            if key in lookup:ids_by_row.append((j,lookup[key]))
    assert Counter(k for j,k in ids_by_row)==Counter({i:int(n) for i,n in enumerate(ix[:,13])})
    assert len(ids_by_row)==2472
    return [np.frombuffer(a,dtype='int8').reshape(2,12,12)[:,4:,4:].astype(np.int64) for a in accepted],ix[:,14].tolist(),ids_by_row

def canonical(D,A):
    # The constant-diagonal-8 slice of the linear span is the affine
    # line through D,A. A primitive direction V and its pivot-zero
    # intersection (scaled by V[j]) determine it uniquely.
    w=(A-D).ravel()
    g=math.gcd(*map(int,w))
    assert g
    w=w//g
    j=int(np.flatnonzero(w)[0])
    if w[j]<0:w=-w
    offset=D.ravel()*w[j]-D.ravel()[j]*w
    return tuple(map(int,np.concatenate([w,offset])))
def groups():
    Z,comp,seq=reconstruct()
    classes=defaultdict(list)
    for i,(D,A) in enumerate(Z):classes[canonical(D,A)].append(i)
    table=list(classes.values())
    pivots={i:k for k,G in enumerate(table) for i in G}
    return Z,comp,[(j,i,pivots[i]) for j,i in seq],table
def repeated(M):
    f=M.charpoly()
    d=f.gcd(f.diff(f.gen))
    assert f.degree()==8 and f.LC()==1 and not d.is_zero
    return d.degree()
def spectrum(D,A):
    # All 57 directions [1:t] have distinct rational parameters.
    # Stop only for a certified simple member.
    tests=[]
    for t in range(-28,29):
        deg=repeated(D+t*A)
        tests.append(int(deg))
        if not deg:return t,tests
    return None,tests
def matrices(Z):
    return [S.Matrix(B.tolist()) for B in Z]

def rankp(M):
    # arithmetic modulo a prime for the *upper* bound on kernel dimension
    Z=np.array(M.tolist(),dtype=np.int64)%P
    k=0
    for j in range(Z.shape[1]):
        data=np.flatnonzero(Z[k:,j])
        if not len(data):continue
        a=k+data[0]
        Z[[k,a]]=Z[[a,k]]
        Z[k]=(Z[k]*pow(int(Z[k,j]),-1,P))%P
        Z[k+1:]=(Z[k+1:]-Z[k+1:,j:j+1]*Z[k])%P
        k+=1
    return k
def basis(C):
    ns=C.to_DM().to_dense().nullspace().to_Matrix()
    B=[]
    for i in range(ns.rows):
        v=list(map(int,ns[i,:]))
        d=math.gcd(*v)
        if next(y for y in v if y)<0:d=-d
        B.append([x//d for x in v])
    return S.Matrix(len(B),C.cols,[x for r in B for x in r])
def commutant(D,A):
    I=S.eye(8)
    def eq(X):return S.kronecker_product(I,X)-S.kronecker_product(X,I)
    C=eq(D).col_join(eq(A))
    L=basis(C)
    assert 64-rankp(C)==L.rows==L.rank()
    assert C*L.T==S.zeros(128,L.rows)
    m=[L[i,:].reshape(8,8) for i in range(L.rows)]
    assert all(X*D==D*X and X*A==A*X for X in m)
    # Symmetric and skew projections span the respective subspaces.
    S0=S.Matrix.vstack(*[(X+X.T).reshape(1,64) for X in m])
    K0=S.Matrix.vstack(*[(X-X.T).reshape(1,64) for X in m])
    a,b=S0.rank(),K0.rank()
    assert a+b==L.rows and a>=1 and rankp(K0)==b
    return a,b,[list(map(int,r)) for r in L.tolist()]

def mechanism(D,A,deg):
    # Second check over Q[t,x], independent of the prescribed 57 directions.
    x,t=S.symbols('x t')
    f=S.Poly((D+t*A).charpoly(x).as_expr(),x,t)
    h=f.gcd(f.diff(x))
    lam=x-8*(1+t)
    X,Y=D-8*S.eye(8),A-8*S.eye(8)
    common=8-X.col_join(Y).rank()
    assert common>=1
    if min(deg)==1:
        assert h.as_expr()==lam
        m=2
    else:
        q=x**2-16*(t+1)*x+16*(t**2+10*t+1)
        assert min(deg)==5 and S.expand(f.as_expr()-lam**4*q**2)==0
        # The two primitive skew operators below have disjoint support.
        U,V=S.zeros(8),S.zeros(8)
        for W,i,j in [(U,5,0),(U,1,2),(U,6,3),(V,4,7)]:
            W[i,j],W[j,i]=1,-1
        for W,r in ((U,6),(V,2)):
            assert W.T==-W and W.rank()==r and W*D==D*W and W*A==A*W
        assert U*V==V*U==S.zeros(8) and (U+V)**2==-S.eye(8)
        m=4
    assert f.rem(S.Poly(lam**m,x,t)).is_zero
    assert not f.rem(S.Poly(lam**(m+1),x,t)).is_zero
    assert 8-(X-28*Y).rank()==m and common<=m
    return int(common),m

def compute():
    assert all(P%i for i in range(2,1001))
    Z,comp,rows,table=groups()
    print('gradient-3 rows',len(rows),'indexed full triples',len(Z),
          'ordered pairs',len(set(z.tobytes() for z in Z)),'distinct spans',len(table),flush=True)
    assert len(table)==121
    stats=[];comm=[];file=[]
    for k,g in enumerate(table):
        z=Z[g[0]]
        assert {Z[i].tobytes() for i in g}=={z.tobytes(),z[::-1].tobytes()}
        D,A=matrices(z)
        assert D*A!=A*D
        t,degs=spectrum(D,A)
        a,b,L=commutant(D,A)
        rec=dict(id=k,DA=z.tolist(),common_symmetric=a,common_skew=b,
                 simple_t=t,gcd_degrees=degs,constant_eigenspace=None,generic_multiplicity=None)
        if t is None:
            assert len(degs)==57 and min(degs)>0 and a>1
            r,m=mechanism(D,A,degs)
            rec.update(constant_eigenspace=r,generic_multiplicity=m)
        else:assert t==-28 and degs==[0]
        stats.append(rec)
        comm.append(dict(id=k,kernel_rows=L))
    # Reconcile rows, modular replays, and the first 400 comparison cases.
    tally=Counter();distrib=Counter();chars=Counter();detailed=Counter()
    compared=0;weighted=Counter();reps=Counter()
    stream=sha256()
    file.append('source_line\ttriple_line\tpencil_id\tswapped\tcompressed\tdelta_zero\tcomparison400')
    Zdg=[repeated(matrices(z)[0]) for z in Z]
    for j,i,k in rows:
        r=stats[k];ss=r['simple_t'] is not None
        a,b=r['common_symmetric'],r['common_skew']
        stream.update(Z[i].astype('int8').tobytes()+bytes([ss]))
        tally[comp[i],not ss]+=1
        cmp=ss and compared<400
        compared+=int(cmp)
        swapped=int(not np.array_equal(Z[i],Z[table[k][0]]))
        file.append('\t'.join(map(str,[j,i+1,k,swapped,comp[i],int(not ss),int(cmp)])))
        if not ss or cmp:
            detailed["ss=%s: commutant dim %d, skew part rank %d, commute=False, deg gcd(f,f') of Z_D=%d, comp=%s"%(ss,a+b,b,Zdg[i],bool(comp[i]))]+=1
        if not ss:
            distrib[a+b,a,b]+=1
            chars[r['constant_eigenspace'],r['generic_multiplicity']]+=1
        else:weighted[a+b]+=1
        if cmp:reps[a+b]+=1
    assert tally=={(1,False):2032,(1,True):424,(0,True):16}
    detailed['ss true seen']=sum(weighted.values())
    assert detailed==json.loads((inputs/'logs/A33/commutant.log').read_text())['tally']
    assert compared==400 and reps[1]==273
    dig=stream.hexdigest()
    assert dig=='48da08a0902264ec63f0364fae4b411ec867ebfbae45d67d2dd7bc401be3c81d'
    print('ordered full-gradient pencils and exact simple bits',dig)
    non=[r for r in stats if r['simple_t'] is None]
    assert len(non)==23 and sum(len(r['gcd_degrees']) for r in non)==57*23
    print('discriminant zero spans',len(non),'exact repeated-root checks',57*len(non))
    print('nonzero spans',121-len(non),'all with simple direction [1:-28]')
    print('(compression, delta zero) rows',sorted(tally.items()))
    print('(total, symmetric, skew) dimensions on degenerate rows',sorted(distrib.items()))
    print('degenerate (fixed, generic) multiplicities at 8*(b+c) by pencils',
          sorted(Counter((r['constant_eigenspace'],r['generic_multiplicity']) for r in non).items()))
    print('same counts by rows',sorted(chars.items()))
    print('nondegenerate comparison 400, commutant dimensions',sorted(reps.items()))
    print('all nondegenerate rows, commutant dimensions',sorted(weighted.items()))
    print('PASS exact bases and modular upper bounds, noncommutation, original commutant table')
    def encode(recs):return ''.join(json.dumps(r,sort_keys=True,separators=(',',':'))+'\n' for r in recs)
    return {'pencils.jsonl':encode(stats),'kernels.jsonl':encode(comm),'rows.tsv':'\n'.join(file)+'\n'}
if __name__=='__main__':
    for name,body in compute().items():
        path=here/name
        if sys.argv[1:]==['--initialize'] and not path.exists():path.write_text(body)
        assert path.read_bytes()==body.encode(),name
        print('PASS',name,sha256(body.encode()).hexdigest())
