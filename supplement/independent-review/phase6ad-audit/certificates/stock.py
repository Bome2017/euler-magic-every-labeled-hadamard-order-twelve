"""Reproduce the seed discrepancy without instrumentation. Path relocation only."""
from pathlib import Path
import os,sys,hashlib,lzma,tempfile,subprocess,json
if not __debug__:raise SystemExit('assertions required')
for k in ('OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
here=Path(__file__).resolve().parent
src=here.parent/'inputs'
seed=int(sys.argv[1]);assert seed in (1,51)
with tempfile.TemporaryDirectory() as z:
    d=Path(z)
    for f in ['A29/pencil','A30/flag','A31/cert','A32/cert2','A32/blockcrit','A33/thm34','A34/thmB','A34/hunt2B']:
        original=src/'scripts'/(f+'.py')
        s=original.read_text()
        for a in ['A29/work','A30/flag','A30/ex12','A31','A32','A33','A34']:
            s=s.replace('/home/user/tc/'+a,'.')
        assert '/home/user' not in s
        (d/original.name).write_text(s)
    for f in ['h12.txt','sig.txt']:(d/f).write_bytes((src/'scripts/A28'/f).read_bytes())
    (d/'exceptions.txt').write_bytes(lzma.decompress((src/'previous/exceptions.txt.xz').read_bytes()))
    buf=subprocess.check_output([sys.executable,'-I','-B','hunt2B.py','exceptions.txt',str(seed),'12'],cwd=d)
    ref=(src/'logs/A34/hunt2B.log').read_bytes()
    assert (buf==ref)==(seed==51)
    raw=buf.splitlines()
    print('seed',seed,'M 12','matches original',buf==ref,'stdout sha256',hashlib.sha256(buf).hexdigest())
    print('first printed placement at zero-based row',json.loads(raw[1])['row'])
    print(raw[0].decode())
