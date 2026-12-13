# Exact first-order limit of Delta/F along the curve: d_c = derivative at t=0 of n X_c^2/gamma.
import json, sys
from fractions import Fraction as Fr
from math import lcm
sys.set_int_max_str_digits(0)
exec(open('verify_curve.py').read().split("assert all(len(r)==12")[0])   # reuse construction (C, gens, den) only
def X_of(w): return [[sum(w[b]*gens[b][i][j] for b in range(12)) for j in range(12)] for i in range(12)]
Cn=d["Cnum"]; w0,w1=Cn[0],Cn[1]
X0=X_of(w0); X1=X_of(w1)
g0=12*sum(x*x for x in w0[:4])*den**4; g1=12*2*sum(a*b for a,b in zip(w0[:4],w1[:4]))*den**4
dd=[Fr(12*(2*X0[i][j]*X1[i][j]*g0-X0[i][j]**2*g1),g0*g0) for i in range(12) for j in range(12)]
s=sorted(dd); gap=min(b-a for a,b in zip(s,s[1:])); mx=max(abs(x) for x in dd)
r=gap/(12*mx)
import math
print('distinct first derivatives',len(set(dd)),'of 144')
print('predicted lim Delta/F = min gap/(n max|d|) = 2^%.1f = %.3e'%(math.log2(r.numerator)-math.log2(r.denominator), float(r)) if r>0 else 'zero')
