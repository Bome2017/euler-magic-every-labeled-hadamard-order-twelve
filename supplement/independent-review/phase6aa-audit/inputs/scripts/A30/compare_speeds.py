# Compare my a0, a1 (speeds_own.json) with Codex's speeds.json from 77204dd (speeds_codex.json).
import json,sys; from fractions import Fraction as Fr
sys.set_int_max_str_digits(0)
a=json.load(open('speeds_own.json')); b=json.load(open('speeds_codex.json'))
def fr(x): return Fr(x) if not isinstance(x,list) else Fr(int(x[0]),int(x[1]))
a0,a1=fr(a['a0']),fr(a['a1'])
h=lambda s:int(s,16)
c0=Fr(h(b['a0_num']),h(b['a0_den'])); c1=Fr(h(b['a1_num']),h(b['a1_den']))
print('a0 equal',a0==c0,'a1 equal',a1==c1,'products equal',a0*a1==c0*c1)
