# Reindex pass_table.npy by the six edge types of a 4-set {0,1,2,3}. Edge (u,v), u<v, has type
# t = b0 + 2 b1 + 4 b2 + 8 b3 with b0 = [N_D[u,v] = -1], b1 = [N_D[v,u] = -1], b2 = [N_A[u,v] = -1], b3 = [N_A[v,u] = -1].
# bad6[t01,t02,t03,t12,t13,t23] = 1 iff the 4-set admits NO continuous distinguished frame in either orientation.
import numpy as np
from crit import OFF
T=np.load('pass_table.npy')
E=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
t=np.arange(16**6); ts=[(t>>(4*(5-e)))&15 for e in range(6)]   # t01 is the most significant digit
pD=np.zeros_like(t); pA=np.zeros_like(t)
for e,(u,v) in enumerate(E):
    pD|=((ts[e]>>0)&1)<<OFF.index((u,v)); pD|=((ts[e]>>1)&1)<<OFF.index((v,u))
    pA|=((ts[e]>>2)&1)<<OFF.index((u,v)); pA|=((ts[e]>>3)&1)<<OFF.index((v,u))
bad=(~T[pD,pA]).astype(np.uint8); bad.tofile('bad6.bin')
print('bad6 entries:',bad.sum(),'of',len(bad))
