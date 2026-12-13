"""Fixed note 35 replays with passive capture of the hunt2B candidates."""
from pathlib import Path
import tempfile,sys,contextlib,io,os,runpy,hashlib,lzma,json,random
if not __debug__:raise SystemExit("assertions required")
for key in ('OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[key]='1'
import numpy as np
root=Path(__file__).resolve().parents[1]
src=root/'inputs/scripts'; logs=root/'inputs/logs/A34'
p=1000003
assert all(p%i for i in range(2,1001))
def sub(s,from_,to_,n=1):
    assert s.count(from_)==n,from_
    return s.replace(from_,to_)
def prepare(d):
    for i,name in [(29,'pencil'),(30,'flag'),(31,'cert'),(32,'cert2'),(32,'blockcrit'),
                   (33,'thm34'),(34,'thmB'),(34,'negB'),(34,'scalarB'),(34,'hunt2B')]:
        s=(src/f'A{i}'/(name+'.py')).read_text()
        for f in ('A29/work','A30/flag','A30/ex12','A31','A32','A33','A34'):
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
        if name=='hunt2B':s=sub(s,'for _ in range(M):','for slot in range(M):')
        (d/(name+'.py')).write_text(s)
    for f in ('h12.txt','sig.txt'):(d/f).write_bytes((src/'A28'/f).read_bytes())
    (d/'codex').mkdir()
    (d/'codex/scalar_inputs.json').write_bytes((src/'A34/codex/scalar_inputs.json').read_bytes())

def run(key):
    import thmB as tb
    from collections import Counter
    import csv
    fl=tb.fl;fl.setp(p)
    assert key in ('hunt2B','negB','scalarB','controls')
    if key=='controls':
        for v,w in [([[0],[0,0]],False),([[0],[5]],True),([[1,1],[2,2]],False),
                    ([[],[p,2*p]],False),([[0,1],[0],[1,1]],True)]:
            result=tb.strict_gcd(v)
            assert result[0]==w
            print(v,result)
        return
    raw=lzma.decompress((root/'inputs/previous/exceptions.txt.xz').read_bytes())
    assert hashlib.sha256(raw).hexdigest()=='6eab731b0473f60f61bc046178a2ea293d1281da1a1280e29fe142c63f8c4b07'
    Path('exceptions.txt').write_bytes(raw)
    cases=[];seeds=[];trials=[];stages=Counter()
    test=fl.crit3
    def crit(F,v,R):
        st=test(F,v,R)
        if key=='hunt2B':
            trials.append(dict(v=v.tolist(),R=np.array(R).tolist(),status=st))
        stages[st]+=1
        return st
    fl.crit3=crit
    if key=='hunt2B':
        probe=tb.c2.direct
        def direct(F,n):
            g=sys._getframe(1).f_globals
            trials.clear()
            hits=probe(F,n)
            assert len(trials)==n==10
            record=dict(row=g['li'],slot=g['slot'],C=((g['C']+p//2)%p-p//2).tolist(),
                        flags=g['o'],hits=hits,probe_status=[t['status'] for t in trials])
            record['matrix_digest']=hashlib.sha256(np.asarray(F,dtype='<i8').tobytes()).hexdigest()
            if not hits and not g['o']['comp']:
                record['probes']=list(trials)
                print('raw target',g['li'],g['slot'],record['probe_status'],file=sys.stderr,flush=True)
            elif hits:
                record['probe']=next(r for r in trials if r['status']=='ok')
            cases.append(record)
            return hits
        tb.c2.direct=direct
        forms=fl.forms
        def watch(H,s,C):
            g=sys._getframe(1).f_globals
            if C is g.get('C') and g.get('slot')==0:seeds.append(g['li']+1)
            return forms(H,s,C)
        fl.forms=watch
    sys.argv=[key+'.py']+{'negB':['exceptions.txt'],'hunt2B':['exceptions.txt','51','12'],'scalarB':[]}[key]
    s=io.StringIO()
    with contextlib.redirect_stdout(s):runpy.run_path(sys.argv[0],run_name='__main__')
    buf=s.getvalue().encode()
    assert buf==(logs/(key+'.log')).read_bytes(),buf[:460]
    print('PASS',key,'stdout',hashlib.sha256(buf).hexdigest())
    print('stages',sorted(stages.items()))
    if key=='hunt2B':
        with (root/'inputs/previous/rows.tsv').open() as f:
            ids=[int(r['source_line']) for r in csv.DictReader(f,delimiter='\t') if r['delta_zero']=='1']
        assert len(seeds)==440 and seeds==ids
        assert len(cases)==len({(r['row'],r['slot']) for r in cases})==130
        target,=[r for r in cases if 'probes' in r]
        body=''.join(json.dumps(c,sort_keys=True,separators=(',',':'))+'\n' for c in cases).encode()
        path=root/'certificates/hunt.jsonl'
        if init and not path.exists():path.write_bytes(body)
        assert body==path.read_bytes()
        print('PASS 440 pinned seeds and 130 captures',hashlib.sha256(body).hexdigest())
        print('unique target, zero-based row and slot',target['row'],target['slot'])
if __name__=='__main__':
    cwd=Path.cwd();init=sys.argv[2:]==['--initialize']
    with tempfile.TemporaryDirectory() as d:
        prepare(Path(d));os.chdir(d);sys.path.insert(0,d)
        try:run(sys.argv[1])
        finally:os.chdir(cwd)
