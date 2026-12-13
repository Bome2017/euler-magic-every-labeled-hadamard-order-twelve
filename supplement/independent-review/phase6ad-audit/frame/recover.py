"""Independent exact reconstruction of the moved frames recorded by the fixed replay."""
from pathlib import Path
import lzma,hashlib,sys,json,os
if not __debug__:raise SystemExit('assertions required')
import numpy as np
base=Path(__file__).resolve().parent
src=base.parent/'inputs'
p=1000003
I=np.eye(12,dtype=np.int64)
H=np.loadtxt(src/'scripts/A28/h12.txt',dtype=np.int64).reshape(12,12)
sig=np.loadtxt(src/'scripts/A28/sig.txt',dtype=np.int64)
assert np.all(abs(H)==1) and np.array_equal(H@H.T,12*I)
assert sig.shape==(5,12) and all((s!=np.arange(12)).all() and (s[s]==np.arange(12)).all() for s in sig)
lines=lzma.decompress((src/'previous/exceptions.txt.xz').read_bytes()).decode().splitlines()
assert len(lines)==126784

def left(n):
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
L[:4,:4,:4]=left(4);L[4:,4:,4:]=left(8)
P=I[0]+I[4]

def forms(X,s,C):
    assert set(C.ravel())<={0,1,-1} and np.array_equal(C@C.T,I)
    assert np.array_equal(X@X.T,12*I) and (abs(X)==1).all()
    assert np.all(s[s]==np.arange(12)) and (s!=np.arange(12)).all()
    mats=C@L@C.T@X
    assert np.array_equal(mats[0]+mats[4],X)
    def gram(b):
        R=mats[:,np.arange(12),b]
        Z=R@R.T-12*L[0]
        assert not Z[4:,:4].any() and np.all(Z.diagonal()==[-8]*4+[8]*8)
        return Z
    F=np.stack([L[0]-L[4],gram(np.arange(12)),gram(s)])
    assert not (P@F@P).any()
    return F

def reconstruct(r):
    i,*pi=map(int,lines[r['row']].split())
    assert sorted(pi)==list(range(12)) and 0<=i<5
    X=H[:,pi];s=sig[i]
    C=np.array(r['C'],dtype=np.int64)
    assert not C[4:,:4].any() and not C[:4,4:].any()
    F=forms(X,s,C)
    assert hashlib.sha256((F%p).astype('<i8').tobytes()).hexdigest()==r['matrix_digest']
    return F,dict(row_zero_based=r['row'],source_line=r['row']+1,slot_zero_based=r['slot'],
        seed=51,M=12,representative=H.tolist(),pi=pi,X=X.tolist(),sigma_index=i,
        sigma=s.tolist(),C=C.tolist(),P=P.tolist(),F0=F[0].tolist(),FD=F[1].tolist(),FA=F[2].tolist(),
        statuses=r['probe_status'],flags=r['flags'],matrix_digest=r['matrix_digest'])
def records():
    return [json.loads(s) for s in (base.parent/'certificates/hunt.jsonl').read_text().splitlines()]

if __name__=='__main__':
    candidates=records()
    assert len(candidates)==130
    selected=[]
    for r in candidates:
        F,z=reconstruct(r)
        if not r['flags']['comp'] and not r['hits']:
            z['prime']=p;z['modular_probes']=r['probes']
            selected.append(z)
    target,=selected
    out=(json.dumps(target,indent=1,sort_keys=True)+'\n').encode()
    path=base/'unresolved.json'
    if sys.argv[1:]==['--initialize'] and not path.exists():path.write_bytes(out)
    assert out==path.read_bytes()
    print('PASS 130 signed-frame reconstructions by Fano multiplication')
    print('target row, source line, slot',target['row_zero_based'],target['source_line'],target['slot_zero_based'])
    print('sigma index',target['sigma_index'],'pi',target['pi'])
    print('signed 1-based column images',np.array(target['C']).T@np.arange(1,13))
    print('ten statuses',target['statuses'])
    print('target sha256',hashlib.sha256(out).hexdigest())
