"""Replay only the original two examples, checking the proposed fixed inputs and gcds."""
import contextlib, hashlib, io, json, os, runpy, sys, tempfile
from pathlib import Path

if not __debug__:
    raise SystemExit('Run without -O')
here = Path(__file__).resolve().parent
source = here.parent/'inputs'

def replay(source):
    source = Path(source).resolve()
    src = source/'scripts'
    files = ('A29/pencil', 'A30/flag', 'A31/cert', 'A32/cert2',
             'A32/blockcrit', 'A33/thm34', 'A33/counterex34')
    origin = (src/'A33/counterex34.py').read_bytes()
    log = (source/'logs/A33/counterex34.log').read_bytes()
    assert hashlib.sha256(origin).hexdigest() == 'c313ed3f3a5107a8a86e9d713a7732d7ddab978767f4dd46b85db3533f8c549c'
    assert hashlib.sha256(log).hexdigest() == 'b636e100741fd890a1267e11283b700df07ddb30687a7ef32657d722d76455ff'
    points = []
    spectra = []
    def trace(frame,event,value):
        if frame.f_code.co_name == 'pgcd' and event == 'return':
            u = [int(a)%1000003 for a in value]
            while u and not u[-1]:
                u.pop()
            # Never count a zero polynomial as a unit. In both controls a nonconstant gcd is expected.
            assert u and len(u)>1
            spectra.append(len(u)-1)
        if frame.f_code.co_name == 'ss_any' and event == 'call':
            points.append({k:frame.f_globals[k].tolist() for k in ('A','B')})
        return trace
    def watch(frame,event,value):
        if frame.f_code.co_name in ('pgcd','ss_any'):
            return trace(frame,event,value)
    buf=io.StringIO()
    with tempfile.TemporaryDirectory(dir=here) as td:
        for rel in files:
            f=src/(rel+'.py')
            s=f.read_text()
            for folder in ('A29/work','A30/flag','A30/ex12','A31','A32','A33'):
                s=s.replace('/home/user/tc/'+folder,'.')
            assert '/home/user/' not in s
            (Path(td)/f.name).write_text(s)
        old=Path.cwd()
        syspath=sys.path[:]
        try:
            os.chdir(td)
            sys.path.insert(0,td)
            with contextlib.redirect_stdout(buf):
                sys.settrace(watch)
                data=runpy.run_path('counterex34.py', run_name='__main__')
        finally:
            sys.settrace(None)
            sys.path[:]=syspath
            os.chdir(old)
    assert buf.getvalue().encode()==log
    assert len(spectra)==40 and len(points)==2
    points[1].update({k:data[k].tolist() for k in ('A0','B0','S')})
    named=dict(zip(('R','S'),points))
    return (json.dumps(named,sort_keys=True,indent=1)+'\n').encode(), spectra, log

if __name__=='__main__':
    records,spectra,log=replay(source)
    assert records==(here/'examples.json').read_bytes()
    print('PASS counterex34.log',hashlib.sha256(log).hexdigest())
    print(log.decode().rstrip())
    print('PASS fixed examples',hashlib.sha256(records).hexdigest())
    print('strict nonzero gcd checks R,S',len(spectra[:20]),len(spectra[20:]),'minimum degrees',min(spectra[:20]),min(spectra[20:]))
