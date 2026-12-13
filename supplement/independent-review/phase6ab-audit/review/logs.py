"""Arithmetic consistency checks only. No frame generation, no new census."""
from pathlib import Path
import json
if not __debug__:raise SystemExit('enable assertions')
root=Path(__file__).resolve().parents[1]/'inputs/logs'
def records(k,folder='A32'):
    return [json.loads(x) for x in (root/folder/(k+'.log')).read_text().splitlines()]
def log(k,folder='A32'):return records(k,folder)[0]
def sums(d,*parts):return sum(n for k,n in d.items() if all(part in k for part in parts))
for n,f,b,p,w in [(12,12,400,384,125),(20,4,400,386,4),(28,1,160,156,0),(44,0,60,59,0)]:
    t=log('t33_'+str(n));a=t['tally']
    assert sum(a.values())==t['frames']*t['labelings']==sums(a,'g3=True comp=False','direct=yes')
    assert t['contradictions']==0 and sums(a,'x8fin=False')==f
    d=log('bs'+str(n));a=d['tally']
    assert a['frames']==a['g3']==b and a['F3']==b-w and a['F3w (when F3 not certified)']==w
    assert a['proposition applies']==a['F2']==a['  of which direct success']==p
    assert a['labelings with a frame where the proposition applies']==d['labelings']
    print(n,'t33 frames, uncertified',t['frames']*t['labelings'],f,'block pooled, total, F3',p,b,b-w)
for k,dep,sc in [('12',248,3),('20_0',612,3),('20_1',617,11)]:
    d=log('dg'+k)['tally']
    assert sums(d,'F2-failing','not both')==dep and sums(d,'F2-failing')==dep+sc
    assert sums(d,'direct=True','g3=True','comp=False')==dep+sc
    a=log('sc'+k)['tally']
    assert a['scalar frames']==a['direct success']==sums(a,'r=8 lambda=2 ranks=[5, 5] proportional=False')
    assert a['corollary 33.5 certifies']==sums(a,'F3=True')
    print(k,'dg dependent, scalar',dep,sc,'separate sc sample, certified',a['scalar frames'],a['corollary 33.5 certifies'])
for i in range(2):
    d=log('ord20_paley'+str(i+1))
    assert d['base']==i and d['labelings']==20000
    for sign in ['+1','-1']:assert d['tally']['det '+sign+' first frame: success']==20000
a=log('ord12_ctrl')['tally']
assert sums(a,'first frame: gradient')==3 and sums(a,'success within')==40000
assert len(records('ord12_ctrl'))==3
for i in range(4):
    d=log('hard20_'+str(i))
    assert d['tally']['frames']==d['labelings']*d['frames_per']==40000 and d['tally']['failed frames']==0
print('logged order-20 first-frame successes 80000, hardness successes 160000')
print('order-12 control, 3 gradient failures in 2 labeling records')
for n,m in [(12,44),(20,8),(28,1),(36,0),(44,1)]:
    t=log('exp2_'+str(n),'A31')['tally']
    assert t['failed aligned frames']==m==t['aligned frames tested']-t['aligned frames certified']
    if m:
        d=records('diag_'+str(n),'A31')
        assert len(d)==len({(r['labeling'],r['frame']) for r in d})==m
        if n>12:assert all(r['grad_rank']==3 and r['X8Y9'] is None and r['crit3']=={'ok':30} for r in d)
print('orders 20/28/36/44 exp2 C1 misses 8/1/0/1, direct successes 30 of 30 per logged frame')
