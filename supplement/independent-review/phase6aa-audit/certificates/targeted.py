"""Fresh certificates at ALL positions predicted by the exact frame classification.
Original RNG states are neither assumed nor recovered. Replays only order 12."""
import os,sys,subprocess,tempfile,hashlib
from pathlib import Path
from math import factorial
if not __debug__:raise SystemExit("assertions required")
here=Path(__file__).resolve().parent
src=here.parent/'inputs/scripts/A28'
sys.path.insert(0,str(here.parent/'census'))
from summary import coverage,lex,N
def unrank(f,t):
    r=list(range(12));r.remove(f);a=[f]
    for i in range(10,-1,-1):
        k,t=divmod(t,factorial(i));a.append(r.pop(k))
    return a
n=150783
prefix=(src/'h12.txt').read_bytes()+b'\n'+(src/'sig.txt').read_bytes()+b'\n'+str(n).encode()+b'\n'
with tempfile.TemporaryDirectory() as tmp:
    tmp=Path(tmp)
    opts=['-O2','-fsanitize=undefined','-fno-sanitize-recover=all']
    subprocess.run([os.environ.get('CC','cc'),'-std=c11',*opts,here/'targeted.c','-o',tmp/'make'],check=True)
    subprocess.run([os.environ.get('CXX','c++'),'-std=c++17',*opts,here/'checker.cpp','-o',tmp/'check'],check=True)
    rows=tmp/'requests'
    ct=fb=0
    with rows.open('wb') as w:
        w.write(prefix)
        for (i,j),exceptions in sorted(coverage().items()):
            for r in sorted(set(range(0,N,100000)) | exceptions):
                a=unrank(j,r)
                assert lex(a)==r and a[0]==j
                flag=int(r in exceptions)
                w.write((' '.join(map(str,[i,flag]+a))+'\n').encode())
                ct+=1;fb+=flag
    assert ct==n and fb==126784
    print('FRESH positions, explicit fallback',ct,fb,flush=True)
    with (tmp/'out').open('wb') as out,rows.open('rb') as inp:
        out.write(prefix)
        out.flush()
        subprocess.run([tmp/'make'],check=True,stdout=out,stdin=inp)
    sha=hashlib.sha256()
    with rows.open('rb') as r,(tmp/'out').open('rb') as out:
        assert r.read(len(prefix))==out.read(len(prefix))==prefix
        for line,record in zip(r,out,strict=True):
            si,f,*a=line.split()
            assert record.split(maxsplit=15)[:15]==[si,a[0],f]+a
            sha.update(record)
    print('fresh normalized witness rows SHA-256',sha.hexdigest(),flush=True)
    with (tmp/'out').open('rb') as inp:subprocess.run([tmp/'check'],check=True,stdin=inp)
