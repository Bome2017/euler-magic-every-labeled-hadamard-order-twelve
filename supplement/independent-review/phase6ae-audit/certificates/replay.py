"""Replay specific archived controls only. This driver never executes hunt2B or hunt2C."""
from pathlib import Path
import os,sys,hashlib,lzma,tempfile,subprocess,json
if not __debug__:raise SystemExit('enable assertions')
for key in ('OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[key]='1'
here=Path(__file__).resolve().parent
inputs=here.parent/'inputs'
src=inputs/'scripts'
logs=inputs/'logs/A35'
def prepare(d):
    paths=['A29/pencil','A30/flag','A31/cert','A32/cert2','A32/blockcrit','A33/thm34','A34/thmB']
    paths+=['A35/'+s for s in ('thmC','testC','exq','ana','exact22','escape','witness','witness_all')]
    for f in paths:
        original=src/(f+'.py')
        s=original.read_text()
        for a in ['A29/work','A30/flag','A30/ex12','A31','A32','A33','A34','A35']:
            s=s.replace('/home/user/tc/'+a,'.')
        assert '/home/user/' not in s
        (d/original.name).write_text(s)
    for f in ['h12.txt','sig.txt']:(d/f).write_bytes((src/'A28'/f).read_bytes())
    (d/'codex').mkdir()
    (d/'codex/scalar_inputs.json').write_bytes((src/'A34/codex/scalar_inputs.json').read_bytes())
    raw=lzma.decompress((inputs/'previous/exceptions.txt.xz').read_bytes())
    assert hashlib.sha256(raw).hexdigest()=='6eab731b0473f60f61bc046178a2ea293d1281da1a1280e29fe142c63f8c4b07'
    (d/'codex/exceptions.txt').write_bytes(raw)
    # The archived file has a JSON erratum after 'count 16'. The upstream
    # parser counts every JSON line as a frame, including that erratum.
    original=(logs/'ident16.log').read_bytes()
    table,divider,tail=original.partition(b'count 16\n')
    assert divider and json.loads(tail)['row']==78021 and 'note' in json.loads(tail)
    labels=[json.loads(z)['row'] for z in table.splitlines()]
    assert len(labels)==len(set(labels))==16 and 78021 in labels
    assert labels==[json.loads(z)['row'] for z in (logs/'escape.log').read_text().splitlines()[:-1]]
    (d/'ident16.log').write_bytes(table+divider)
    names=[]
    for f in sorted((logs/'hunt2C').glob('seed*.log'),key=lambda x:int(x.stem[4:])):
        name='h_'+f.stem[4:]+'.log'
        (d/name).write_bytes(f.read_bytes())
        names.append(name)
    assert len(names)==33
    return names

def run(key):
    with tempfile.TemporaryDirectory() as temp:
        d=Path(temp);names=prepare(d)
        args={'witness_all':['witness_all.py',*names],'exact22_s3':['exact22.py','h_3.log'],
              'negC':['testC.py','ident','3','codex/exceptions.txt'],
              'scalarC':['testC.py','scalar','3'],'replayC3':['testC.py','replay','3','h_3.log'],
              'escape':['escape.py','1','12']}[key]
        result=subprocess.run([sys.executable,'-I','-B',*args],cwd=d,stdout=subprocess.PIPE,check=True)
        stdout=result.stdout
        target=(logs/(key+'.log')).read_bytes()
        if stdout!=target:
            import difflib
            print(''.join(difflib.unified_diff(target.decode().splitlines(True),stdout.decode().splitlines(True)))[:1200])
            raise AssertionError('archived bytes differ')
        records=stdout.decode().splitlines()
        print('PASS',key,'lines',len(records),'stdout sha256',hashlib.sha256(stdout).hexdigest())
        if key=='witness_all':
            assert len(records)==15 and all(json.loads(s.split(' ',1)[1])['proves_generic_failure'] for s in records)
            print('15 point witnesses with nonzero rank-four member and two independent images')
        elif key=='exact22_s3':
            assert len(records)==36
            print('36 projected gcd records')
        else:print(records[-1])
if __name__=='__main__':run(sys.argv[1])
