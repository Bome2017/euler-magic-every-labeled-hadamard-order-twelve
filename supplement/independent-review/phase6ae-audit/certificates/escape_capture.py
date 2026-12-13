"""Passive trace of the 16 archived labelings at the fixed 12+12 placements."""
from pathlib import Path
import sys,os,io,tempfile,contextlib,runpy,json,hashlib,csv
sys.path.insert(0,str(Path(__file__).resolve().parent))
from replay import prepare,inputs,logs,here
import numpy as np
if not __debug__:raise SystemExit('assertions required')
def capture():
    import thmC as tc
    fl=tc.fl
    p=tc.P
    rows=[int(r['source_line'])-1 for r in csv.DictReader((inputs/'previous/rows.tsv').open(),delimiter='\t') if r['compressed']=='0']
    assert len(set(rows))==len(rows)==16
    assert [json.loads(line)['row'] for line in Path('ident16.log').read_text().splitlines() if line.startswith('{')]==rows
    orig=fl.forms; cp=tc.tb.t34.charpoly; judge=fl.crit3
    seen=[];roots=[];pairs=[]
    def forms(H,s,C):
        g=sys._getframe(1).f_globals
        i=len(seen)
        assert i<384 and rows[i//24]==g['r'] and g['block']==(i%24<12)
        V=(C+p//2)%p-p//2
        assert np.array_equal(V@V.T,np.eye(12,dtype=int)) and set(V.ravel())<={0,-1,1}
        im=list(map(int,V.T@np.arange(1,13)))
        if g['block']:assert sorted(map(abs,im[:4]))==[1,2,3,4]
        F,gen=orig(H,s,C)
        item=dict(row=g['r'],kind='block' if g['block'] else 'general',slot=i%12,
                  signed_images=im,probe_count=0,forms_sha256=hashlib.sha256(np.array(F,dtype='<i8').tobytes()).hexdigest())
        seen.append(item)
        return F,gen
    def char(M):
        a=sys._getframe(1).f_locals
        seen[-1]['bc']=[a['b'],a['c']]
        return cp(M)
    def crit(F,v,R):
        ans=judge(F,v,R)
        item=seen[-1]
        item['probe_count']+=1
        if ans=='ok' and 'v' not in item:item['v']=v.tolist()
        return ans
    fl.forms=forms;tc.tb.t34.charpoly=char;fl.crit3=crit
    sys.argv=['escape.py','1','12']
    buf=io.StringIO()
    with contextlib.redirect_stdout(buf):runpy.run_path('escape.py',run_name='__main__')
    assert buf.getvalue().encode()==(logs/'escape.log').read_bytes()
    assert len(seen)==384 and all(r['probe_count']==3 and 'v' in r and 'bc' in r for r in seen)
    return ''.join(json.dumps(r,sort_keys=True,separators=(',',':'))+'\n' for r in seen).encode()
if __name__=='__main__':
    init=sys.argv[1:]==['--initialize']
    cwd=Path.cwd()
    with tempfile.TemporaryDirectory() as z:
        prepare(Path(z));sys.path.insert(0,z);os.chdir(z)
        try:out=capture()
        finally:os.chdir(cwd)
    f=here/'escape.jsonl'
    if init and not f.exists():f.write_bytes(out)
    assert out==f.read_bytes()
    print('PASS 16 distinct rows, 192 block and 192 general placements')
    print('PASS escape capture',hashlib.sha256(out).hexdigest())
