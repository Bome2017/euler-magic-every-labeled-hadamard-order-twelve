# Which single-mark conditions force a pass for every partner pattern?
import numpy as np
from crit import *
T=np.load('pass_table.npy'); N=all_patterns()
sym=np.array([(n==n.T).all() for n in N]); anti=np.array([(n+n.T==2*np.eye(4)).all() for n in N])
print('A antisymmetric -> pass for every N_D:', T[:,anti].all(), '; D antisymmetric -> pass for every N_A:', T[anti,:].all())
print('rows (N_D) passing with every N_A:',T.all(1).sum(),'; columns (N_A) passing with every N_D:',T.all(0).sum())
ss=T[np.ix_(sym,sym)]; print('sym/sym pass',ss.sum(),'of',ss.size)
# within sym/sym, by sign structure: classify symmetric patterns by the graph of -1 edges
S=np.where(sym)[0]
def graph(k): n=N[k]; return tuple(int(n[u,v]<0) for u in range(4) for v in range(u+1,4))
import collections
fail=collections.Counter()
for a in S:
    for b in S:
        if not T[a,b]: fail[(sum(graph(a)),sum(graph(b)))]+=1
print('sym/sym failures by (number of -1 edges in D, in A):',sorted(fail.items()))
# switching class: symmetric N = D J D type? two-graph parity: product of signs around each triangle
def tri(k):
    n=N[k]; return tuple(int(n[a,b]*n[b,c]*n[a,c]) for a,b,c in ((0,1,2),(0,1,3),(0,2,3),(1,2,3)))
f2=collections.Counter(); tot=collections.Counter()
for a in S:
    for b in S:
        key=(sum(t<0 for t in tri(a)),sum(t<0 for t in tri(b))); tot[key]+=1
        if not T[a,b]: f2[key]+=1
print('sym/sym by (negative triangles in D, in A): fail/total',sorted((k,f2[k],tot[k]) for k in tot))
