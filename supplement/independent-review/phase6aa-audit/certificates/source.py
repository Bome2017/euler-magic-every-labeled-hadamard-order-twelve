"""Replay the supplied Python certificate program, relocating only its two absolute import paths."""
import os, shutil, subprocess, sys, tempfile
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import check as v
if not __debug__:raise RuntimeError('Enable assertions')
data=v.load_sample()
with tempfile.TemporaryDirectory() as wd:
    root=Path(wd)
    for key,payload in data.items():(root/key).write_bytes(payload)
    for name in ('h12.txt','sig.txt'):shutil.copyfile(v.base/name,root/name)
    shutil.copyfile(v.src/'scripts/A29/pencil.py',root/'pencil.py')
    for name,old,new in [('flag.py','/home/user/tc/A29/work/pencil.py','pencil.py'),
                         ('verify_cert.py','/home/user/tc/A30/flag','.')]:
        s=(v.src/'scripts/A30'/name).read_text()
        assert s.count(old)==1
        (root/name).write_text(s.replace(old,new))
    env=dict(os.environ,VECLIB_MAXIMUM_THREADS='1',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
    msg=subprocess.check_output([sys.executable,'-I','-B','verify_cert.py',*sorted(data)],cwd=wd,env=env)
    assert msg==b'certificates re-verified 12000\n'
    print(msg.decode(),end='')
    print('PASS supplied Python verifier on archived rows, import paths relocated, no skipped record')
