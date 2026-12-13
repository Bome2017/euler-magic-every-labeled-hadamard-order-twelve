"""Fixed negative controls, provenance reconciliation and the scalar probe count.
Neither hunt driver is executed."""
from pathlib import Path
import contextlib,io,runpy,os,re,json,hashlib,tempfile,sys,random
sys.path.insert(0,str(Path(__file__).resolve().parent))
from replay import inputs,src,logs,prepare
import numpy as np
if not __debug__:raise SystemExit('assertions required')
def history():
    old=(src/'A34/hunt2B.py').read_text()
    newer=(src/'A35/hunt2C.py').read_text()
    assert '\n'.join(newer.splitlines()[2:])==old.rstrip().replace(
        'd=tb.c2.direct(F,10)>0','dn=tb.c2.direct(F,10); d=dn>0').replace(
        "if not o['comp'] and len(found)<10: found.append(dict(row=li,C=C.tolist(),o=o,direct=d))",
        "if not o['comp']: found.append(dict(row=li,s=s,Pm=Pm,C=C.tolist(),o=o,direct=dn))")
    print('PASS static comparison, two code lines, identical random-consuming calls')
    summary=(logs/'seedsearch.txt').read_text().splitlines()
    seen=set();fail=0
    for line in summary[:-1]:
        pattern=r'seed (\d+): "g3 false": (\d+), "ss true": (\d+), failing-noncompressed (\d*)'
        g=re.fullmatch(pattern,line)
        seed,ng,ss,nf=[int(x or 0) for x in g.groups()]
        L=(logs/f'hunt2C/seed{seed}.log').read_text().splitlines()
        t=json.loads(L[0])['tally']
        assert (ng,ss)==(t['g3 false'],t['ss true'])!=(92,5058)
        assert sum(json.loads(r)['direct']==0 for r in L[1:])==nf
        seen.add(seed);fail+=nf
    assert len(seen)==33 and 51 not in seen and fail==15
    print('PASS 33 frozen summaries, 15 failures, seed 51 absent')
    oldout=(inputs/'logs/A34/hunt2B.log').read_bytes()
    prior=inputs/'previous'
    assert hashlib.sha256(oldout).hexdigest() in (prior/'stock51.log').read_text()
    assert 'matches original True' in (prior/'stock51.log').read_text()
    assert 'matches original False' in (prior/'stock1.log').read_text()
    frame=(prior/'unresolved.json').read_bytes()
    digest=hashlib.sha256(frame).hexdigest()
    assert digest=='ab09acf05269d71fb4728ffe7ad2380e3e70b3cd57eb6c49e19ddac44e555288'
    z=json.loads(frame)
    assert (z['seed'],z['row_zero_based'],z['source_line'],z['slot_zero_based'])==(51,73493,73494,9)
    ms=(inputs/'manuscript/obstruction.tex').read_text()
    assert digest in ms
    assert ''.join(ms.split()).find('0,7,4,2,9,3,5,1,11,8,10,6')>=0
    assert list(map(int,z['pi']))==[0,7,4,2,9,3,5,1,11,8,10,6]
    assert all(v['status']=='H1,H2 dependent on S' for v in z['modular_probes']) and len(z['modular_probes'])==10
    print('PASS inherited seed 51, row 73493, slot 9, accepted frame',digest)
    print('PASS original seed 1 differs, no seed generation')
def guards():
    import thmC as tc
    p=tc.P;tc.fl.setp(p)
    assert all(p%i for i in range(2,1001))
    for polynomials,truth in [([],False),([[0],[0,0],[p,0]],False),([[0],[5,0]],True),
                               ([[1,1],[2,2]],False),([[0],[0,1],[2,1]],True)]:
        assert tc.tb.strict_gcd(polynomials)[0]==truth
    print('PASS strict gcd rejects empty, zero and nonunit families, skips zero projections')
    # Coefficients c1,c2 sampled in pairs. Provide a dependent pair then an independent one.
    R=[np.eye(9,dtype=np.int64),np.diag(np.arange(1,10,dtype=np.int64)),np.zeros((9,9),dtype=np.int64)]
    def fixed(seq):
        it=iter(seq);random.randrange=lambda *args:next(it)
        return it
    rand=random.randrange;projections=tc.tb._line_polys
    try:
        tc.tb._line_polys=lambda *a:[[0],[7,0]]
        it=fixed([1,0,0,2,0,0,1,0,0,0,1,0])
        assert tc.R2_line_empty(R) and next(it,None) is None
        fixed([1,0,0,0,0,1])
        assert not tc.R2_line_empty(R)   # unit gcd, but bad infinity
        tc.tb._line_polys=lambda *a:[[0],[0,0]]
        fixed([1,0,0,0,1,0])
        assert not tc.R2_line_empty(R)   # good infinity, all zero
        tc.tb._line_polys=projections
        fixed([1,0,0,0,0,1]*3)
        # Keep actual projection arithmetic while fixing only the endpoint draws.
        it=iter([1,0,0,0,0,1]*3)
        local=random.Random(10)
        random.randrange=lambda *args:next(it) if sys._getframe(1).f_code.co_filename.endswith('thmC.py') else local.randrange(*args)
        assert not tc.R2fin(R) and next(it,None) is None
        # In this net aI+b diag(1..9) has rank>=8 except at [0:0:1].
        # Three lines through that point fail to certify a geometrically finite locus.
    finally:
        random.randrange=rand;tc.tb._line_polys=projections
    print('PASS dependent redraw, infinity guard, all-zero guard, finite locus missed by three lines')
    import exq
    import sympy as S
    assert exq.proj_minor_gcd(S.zeros(9),3,rng=random.Random(4)) is None
    print('PASS exact zero family returns no gcd certificate')
    direct=tc.c2.direct;observed=[]
    def capture(F,n):
        n_ok=direct(F,n);observed.append((n_ok,n))
        return n_ok
    tc.c2.direct=capture
    sys.argv=['testC.py','scalar','3']
    out=io.StringIO()
    with contextlib.redirect_stdout(out):runpy.run_path('testC.py',run_name='__main__')
    assert out.getvalue().encode()==(logs/'scalarC.log').read_bytes()
    assert observed==[(20,20)]*5
    print('PASS five scalar fixtures, 20/20 recorded probes at each in the fixed replay')
if __name__=='__main__':
    history()
    wd=Path.cwd()
    with tempfile.TemporaryDirectory() as d:
        prepare(Path(d));sys.path.insert(0,d);os.chdir(d)
        try:guards()
        finally:os.chdir(wd)
