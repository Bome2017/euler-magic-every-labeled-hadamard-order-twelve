"""Guarded reproduction of pinned note 34 scripts. Only the eight fixed runs.
Read-only inputs, no new seeds or labels. The control mode uses synthetic data."""
from pathlib import Path
import tempfile,sys,contextlib,io,os,runpy,hashlib,lzma,json,random
if not __debug__:raise SystemExit("assertions required")
for key in ('OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[key]='1'
import numpy as np
root=Path(__file__).resolve().parents[1]
src=root/'inputs/scripts'; logs=root/'inputs/logs/A33'
p=1000003
assert all(p%i for i in range(2,1001))
def sub(s,from_,to_,n=1):
    assert s.count(from_)==n,from_
    return s.replace(from_,to_)
def prepare(d):
    for i,name in [(29,'pencil'),(30,'flag'),(31,'cert'),(32,'cert2'),(32,'blockcrit'),
                   (33,'thm34'),(33,'negctl34'),(33,'scan34'),(33,'commutant')]:
        s=(src/f'A{i}'/(name+'.py')).read_text()
        for f in ('A29/work','A30/flag','A30/ex12','A31','A32','A33'):
            s=s.replace('/home/user/tc/'+f,'.')
        assert '/home/user/' not in s
        if name=='cert2':
            s=sub(s,'len(ptrim(g))<=1','len(ptrim(g))==1',2)
            s=sub(s,'finite_part_empty and fl.rank(K2)>8',
                  'finite_part_empty and fl.rank(K2)>8 and fl.rank([K1.ravel(),K2.ravel()])==2')
        if name=='blockcrit':
            s=sub(s,'len(cert2.ptrim(g))<=1 and fl.rank(K2)>6',
                  'len(cert2.ptrim(g))==1 and fl.rank(K2)>6 and fl.rank([K1.ravel(),K2.ravel()])==2')
        if name=='thm34':
            s=sub(s,'def ss_cert(F,tries=3):','hits=[]\ndef ss_cert(F,tries=3):')
            s=sub(s,"if len(c2.ptrim(c2.pgcd(f,deriv(f))))<=1: return True",
                  "assert len(f)==9 and f[8]==1\n        if len(c2.ptrim(c2.pgcd(f,deriv(f))))==1:\n            hits.append((b,c)); return True")
        (d/(name+'.py')).write_text(s)
    for f in ('h12.txt','sig.txt'):(d/f).write_bytes((src/'A28'/f).read_bytes())
def controls(t):
    I=np.eye(12,dtype=np.int64);I8=I[4:,4:]
    def u(M):
        A=np.zeros_like(I);A[4:,4:]=M;return A
    # Reject all-zero projected polynomials even with full rank at infinity.
    F=[I,np.diag(I[4]),np.diag(I[5])]
    old=random.randrange
    def inject(seq):
        it=iter(seq)
        random.randrange=lambda *a:next(it)
    def ones(a,b):return np.ones((a,b),dtype=np.int64)
    try:
        t.c2.randmat=t.bc.cert.randmat=ones
        inject([0,1,0,1,0,0]);assert not t.c2.x8_on_line_empty(F)
        inject([0,1,0,1,0,0]);assert not t.bc.unet_rank_le6_finite(F,tries=1)
        assert not t.c2.ptrim(t.c2.pgcd([0],[0]))
        assert len(t.c2.ptrim(t.c2.pgcd([0],[2])))==1
        def diagonal(v):return u(np.diag(v))
        # Eigenvalues of the first two slots are b and c. Three distinct projective
        # probes collide yet b=1,c=2 gives a simple member.
        X=diagonal([1,0,3,4,5,6,7,8]);Y=diagonal([0,1,0,0,0,0,0,0])
        inject([1,1,1,3,1,4]);assert not t.ss_cert([I,X,Y])
        inject([1,2]);assert t.ss_cert([I,X,Y])
        # diag(1, ..., 7, p+1) has simple spectrum over Q but a collision mod p.
        R=diagonal([1,2,3,4,5,6,7,p+1])
        inject([1,1,2,3,3,4]);assert not t.ss_cert([I,R,u(0*I8)])
        inject([1,1]);assert t.ss_cert([I,diagonal(range(1,9)),u(0*I8)])
        inject([1,1,2,3,3,4]);assert not t.ss_cert([I,diagonal([1,1,3,4,5,6,7,8]),u(0*I8)])
        # Dependent projected generators, but a simple member still exists.
        L=[I,diagonal(range(1,9)),u(0*I8)]
        assert not t.bc.unet_rank_le6_finite(L)
    finally:random.randrange=old
    print("PASS zero gcd and both line guards, repeated eigenvalue, three misses, bad prime and noninjective projection")
def run(key):
    import thm34 as t
    t.fl.setp(p)
    if key=='controls':return controls(t)
    data=(logs/(key+'.log')).read_bytes()
    seeds={'s12':(1,12,100,4),'s20':(2,20,100,4),'f12':(3,12,400,12),
           'f20':(4,20,300,12),'s28':(5,28,40,4),'s44':(6,44,12,3)}
    if key in seeds:
        script='scan34.py';args=list(map(str,seeds[key]))+(['f2fail'] if key.startswith('f') else [])
    else:
        assert key in ('negctl34','commutant')
        script=key+'.py';args=['exceptions.txt']+(['400'] if key=='commutant' else [])
        rows=lzma.decompress((root/'inputs/previous/exceptions.txt.xz').read_bytes())
        assert hashlib.sha256(rows).hexdigest()=='6eab731b0473f60f61bc046178a2ea293d1281da1a1280e29fe142c63f8c4b07'
        Path('exceptions.txt').write_bytes(rows)
    # Record each g3 row's ordered octonion blocks, and the outcome of ss_cert.
    rec=[]
    probe=t.ss_cert
    def capture(F):
        before=len(t.hits)
        ok=probe(F)
        assert len(t.hits)==before+int(ok)
        if key not in seeds:
            Z=np.stack([K[4:,4:] for K in F[1:]])
            assert (Z<=8).all() or np.max(abs((Z+p//2)%p-p//2))<=8
            rec.append(((Z+p//2)%p-p//2).astype('int8').tobytes()+bytes([ok]))
        return ok
    t.ss_cert=capture
    sys.argv=[script,*args]
    buf=io.StringIO()
    with contextlib.redirect_stdout(buf):
        runpy.run_path(script,run_name='__main__')
    assert buf.getvalue().encode()==data,buf.getvalue()
    print('PASS',key,'original stdout',hashlib.sha256(data).hexdigest(),'simple probes accepted',len(t.hits))
    if key in seeds:
        d=json.loads(data)
        assert d['ss_r6_disagree']==0
        a=d['tally'];N=a['frames']
        assert len(t.hits)==N==a['  applies, direct success']==a['ss=True r6fin=True']==a['theorem 34.1 applies']
    else:
        assert len(rec)==2472 and len(t.hits)==2032
        digest=hashlib.sha256(b''.join(rec)).hexdigest()
        print('ordered full-gradient pencils and ss bits',digest)
def main():
    wd=Path.cwd()
    with tempfile.TemporaryDirectory() as temp:
        prepare(Path(temp));os.chdir(temp);sys.path.insert(0,temp)
        try:run(sys.argv[1])
        finally:os.chdir(wd)
if __name__=='__main__':main()
