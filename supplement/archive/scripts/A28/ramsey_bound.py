# Crude recursive upper bound R(a_1..a_r) <= 2 - r + sum_i R(..a_i - 1..), with R(..,2,..) = R(without the 2) and R(a) = a,
# using the exact values R(3,3)=6, R(3,4)=9, R(4,4)=18, R(3,3,3)=17 where they apply. Only to show scale.
from functools import lru_cache
KNOWN={(3,3):6,(3,4):9,(4,4):18,(3,3,3):17}
@lru_cache(None)
def R(t):
    t=tuple(sorted(x for x in t if x>2))
    if len(t)==0: return 2
    if len(t)==1: return t[0]
    if t in KNOWN: return KNOWN[t]
    return 2-len(t)+sum(R(t[:i]+(t[i]-1,)+t[i+1:]) for i in range(len(t)))
for r in (2,3,4,5): print('R_%d(4) <= %d by this recursion'%(r,R((4,)*r)))
