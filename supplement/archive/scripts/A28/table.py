# Full pass table over pairs (N_D, N_A) of unit-diagonal 4x4 sign patterns, union over the two orientation families.
import sys, numpy as np, time
sys.path.insert(0,'/home/user/tc/A28'); from crit import *
N=all_patterns(); data=[fG(N,E) for E in LAM]
T=np.zeros((4096,4096),dtype=bool); t0=time.time()
for p in range(4096):
    for (f,G) in data:
        T[p]|=passes(np.repeat(f[p:p+1],4096,0),np.repeat(G[p:p+1],4096,0),f,G)
np.save('pass_table.npy',T)
print('pairs (N_D, N_A) admitting a continuous distinguished frame: %d of %d (%.4f); %.0fs'%(T.sum(),T.size,T.mean(),time.time()-t0))
