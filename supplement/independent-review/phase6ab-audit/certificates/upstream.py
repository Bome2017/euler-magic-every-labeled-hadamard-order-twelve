"""Isolated replays of the pinned order-12 controls. No additional labelings.
All legacy absolute paths are relocated to a temporary directory. Each original
positive line exit is required to pass a fail-closed check as well."""
from pathlib import Path
from collections import Counter
import tempfile,sys,contextlib,io,os,runpy,hashlib,lzma,json
if not __debug__:raise SystemExit("assertions required")
for key in ('OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[key]='1'
import numpy as np
root=Path(__file__).resolve().parents[1]
src=root/'inputs/scripts'; log=root/'inputs/logs/A32'
p=1000003
assert all(p%i for i in range(2,1001))
def prepare(d):
    for i,name in [(29,'pencil'),(30,'flag'),(31,'cert'),(32,'cert2'),(32,'blockcrit'),(32,'negctl12'),(32,'scalar_case'),(32,'blockscan')]:
        s=(src/f'A{i}'/(name+'.py')).read_text()
        for f in ('A29/work','A30/flag','A30/ex12','A31','A32'):
            s=s.replace('/home/user/tc/'+f,'.')
        assert '/home/user/' not in s
        (d/(name+'.py')).write_text(s)
    for f in ('h12.txt','sig.txt'):(d/f).write_bytes((src/'A28'/f).read_bytes())
def validate_line(K1,K2,g,n,counts,fl):
    # called only on legacy true exits, without consuming any random draws
    assert fl.rank([K1.flatten(),K2.flatten()])==2
    assert len(g)>=1 and int(g[0])%p and not any(int(x)%p for x in g[1:])
    assert fl.rank(K2)>=n
    counts['valid positive line exits']+=1

def run(mode):
    import cert2 as c2
    fl=c2.fl
    import blockcrit as bc
    fl.setp(p)
    counts=Counter(); scalar=[]; byframe=[]
    # Wrap the original functions via a return trace that reads their locals.
    def trace(f,ev,arg):
        if ev=='return' and arg:
            a=f.f_locals
            validate_line(a['K1'],a['K2'],a['g'],9 if f.f_code.co_name=='x8_on_line_empty' else 7,counts,fl)
        return trace
    def enter(f,ev,arg):
        return trace if f.f_code.co_name in ('x8_on_line_empty','unet_rank_le6_finite') else None
    def wrap(M,attr):
        original=getattr(M,attr)
        def checked(*args,**kwargs):
            sys.settrace(enter)
            try:return original(*args,**kwargs)
            finally:sys.settrace(None)
        setattr(M,attr,checked)
    wrap(c2,'x8_on_line_empty')
    wrap(bc,'unet_rank_le6_finite')
    if mode=='negative':
        test='negctl12';key='negctl12';par=['exceptions.txt']
        rows=lzma.decompress((root/'inputs/previous/exceptions.txt.xz').read_bytes())
        assert hashlib.sha256(rows).hexdigest()=='6eab731b0473f60f61bc046178a2ea293d1281da1a1280e29fe142c63f8c4b07'
        Path(par[0]).write_bytes(rows)
        certify=c2.certify2
        def trace2(F):
            a=certify(F)
            if a['g3']:
                # fixed center gradient of each of the two marked quadrics is sign-normalized
                key=hashlib.sha256(np.array(F,dtype='<i8').tobytes()).hexdigest()
                byframe.append([key,a['comp'],a['x8fin']])
            return a
        c2.certify2=trace2
    elif mode=='block':
        import sympy as S
        strict=[]
        def repeated(M):
            a=S.Matrix(((M[4:,4:]+p//2)%p-p//2).tolist())
            assert a==a.T and max(map(abs,a))<=8
            h=a.charpoly()
            return h.gcd(h.diff(h.gen)).degree()>0
        test='blockscan';key='bs12';par=['1','12','100','4']
        oc=bc.blockcheck
        def block(F):
            r=oc(F)
            if r['prop']:
                counts['strong' if r['F3'] else 'weak only']+=1
                if not r['F3']:
                    counts['weak with repeated D or A eigenvalue' if any(repeated(M) for M in F[1:]) else 'weak remainder']+=1
            strict.append(bool(r['g3'] and r['F2'] and r['F3']))
            return r
        bc.blockcheck=block
    elif mode=='scalar':
        test='scalar_case';key='sc12';par=['33','12','300','20','0']
        saved=fl.forms
        def capture(H,s,C):
            F,A=saved(H,s,C)
            if all(not np.any((M[:4,:4]-M[0,0]*np.eye(4,dtype=np.int64))%p) for M in F[1:]):
                signed=(C+p//2)%p-p//2
                assert np.array_equal(signed@signed.T,np.eye(12,dtype=np.int64))
                scalar.append(dict(H=np.asarray(H).tolist(),sig=list(map(int,s)),C=signed.tolist()))
            return F,A
        fl.forms=capture
        check=bc.unet_rank_le6_empty
        def status(F):
            yes=check(F)
            scalar[-1]['has_F3_certificate']=bool(yes)
            return yes
        bc.unet_rank_le6_empty=status
    else:raise ValueError(mode)
    sys.argv=[test+'.py',*par]
    buffer=io.StringIO()
    with contextlib.redirect_stdout(buffer):
        runpy.run_path(sys.argv[0],run_name='__main__')
    b=buffer.getvalue().encode()
    assert b==(log/(key+'.log')).read_bytes(),b
    print('PASS original order-12 log',key,hashlib.sha256(b).hexdigest())
    print(b.decode(),end='')
    print('additional checks',sorted(counts.items()))
    if mode=='negative':
        assert len(byframe)==2472 and counts['valid positive line exits']==904
        assert len({t[0] for t in byframe})==608
        assert len({tuple(t) for t in byframe})==608
        # Compare the complete modular multiset with exact indexed triples by digest.
        sys.path.insert(0,str(root/'obstructions'))
        import classify as c
        expected=Counter()
        records=np.loadtxt(root/'obstructions/index.txt',dtype=np.int64)
        u=records[:,1:13]
        D=c.form(u)
        A=c.form(np.take_along_axis(u,c.S[records[:,0]],axis=1))
        for r,d,a in zip(records,D,A):
            arr=np.array([c.G,d,a],dtype=np.int64)%p
            k=hashlib.sha256(arr.astype('<i8').tobytes()).hexdigest()
            expected[k,bool(r[14]),bool(r[16])]+=int(r[13])
        assert Counter(map(tuple,byframe))==expected
        print('all 2472 gradient-rank-three rows match exact index by triple, status and multiplicity')
    if mode=='block':
        assert len(strict)==400 and counts['weak only']==119 and counts['strong']==265
        print('labelings with a strong certificate',sum(any(strict[i:i+4]) for i in range(0,400,4)))
    if mode=='scalar':
        assert len(scalar)==5 and sum(t['has_F3_certificate'] for t in scalar)==3
        path=root/'certificates'/'scalar_inputs.json'
        b=(json.dumps(scalar,sort_keys=True,separators=(',',':'))+'\n').encode()
        assert b==path.read_bytes()
        print('PASS fixed scalar inputs',hashlib.sha256(b).hexdigest())
def main():
    cwd=Path.cwd()
    with tempfile.TemporaryDirectory() as t:
        wd=Path(t);prepare(wd)
        os.chdir(wd)
        sys.path.insert(0,t)
        try:run(sys.argv[1])
        finally:os.chdir(cwd)
if __name__=='__main__':main()
