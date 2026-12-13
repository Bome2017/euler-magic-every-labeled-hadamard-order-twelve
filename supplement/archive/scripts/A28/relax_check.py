# Independent check of the m = 12 relaxation witness from relax.c: rebuild N_D, N_A and test every 4-set with crit.passes.
import numpy as np, itertools
from crit import *
import sys
s=(sys.argv[1] if len(sys.argv)>1 else "000000002a 000000e8a 6677d5d1 7dd70a7 7d9b91 6beb6 bee2 286 a7 1").split(); m=len(s)+1
ND=np.ones((m,m),dtype=np.int64); NA=np.ones((m,m),dtype=np.int64)
for u in range(m-1):
    for k,ch in enumerate(s[u]):
        v=u+1+k; t=int(ch,16)
        ND[u,v]=1-2*(t&1); ND[v,u]=1-2*((t>>1)&1); NA[u,v]=1-2*((t>>2)&1); NA[v,u]=1-2*((t>>3)&1)
good=0
for I in itertools.combinations(range(m),4):
    I=list(I); D=ND[np.ix_(I,I)][None]; A=NA[np.ix_(I,I)][None]
    for E in LAM:
        fD,GD=fG(D,E); fA,GA=fG(A,E)
        if passes(fD,GD,fA,GA)[0]: good+=1; break
print('relaxation witness on %d vertices: 4-sets admitting a continuous distinguished frame: %d of %d'%(m,good,sum(1 for _ in itertools.combinations(range(m),4))))
print('N_D symmetric on %d of %d pairs'%(sum(ND[u,v]==ND[v,u] for u in range(m) for v in range(u+1,m)),m*(m-1)//2))
