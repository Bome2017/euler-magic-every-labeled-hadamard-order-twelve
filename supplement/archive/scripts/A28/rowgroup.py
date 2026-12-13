# Row automorphism group of the order-12 Hadamard matrix: a in S12 with aH = D H Q (D diagonal signs, Q signed perm).
# Elements found by random sampling and an exact equivalence test; group closure by BFS; then orbits of this group on
# the 10395 fixed-point-free involutions of 12 points (the possible sigma).
import sys, numpy as np, itertools
sys.path.insert(0,'/home/user/tc')
from hadgen import paley1
H=paley1(11).astype(np.int64); n=12
def canon_cols(M,j0):
    M=M*M[:,[j0]]; M=M*M[[0],:]; return sorted(map(tuple,M.T))
REF=canon_cols(H,0)
def inG(a): M=H[list(a)]; return any(canon_cols(M,j0)==REF for j0 in range(n))
rng=np.random.default_rng(1); gens=[]
while len(gens)<6:
    a=tuple(rng.permutation(n))
    if inG(a): gens.append(a)
def mul(p,q): return tuple(p[q[i]] for i in range(n))
G={tuple(range(n))}; frontier=list(G)
while frontier:
    new=[]
    for g in frontier:
        for s in gens:
            h=mul(s,g)
            if h not in G: G.add(h); new.append(h)
    frontier=new
print('row group order:',len(G))
assert all(inG(g) for g in list(G)[:300])
# matchings
def matchings(pts):
    if not pts: yield (); return
    a=pts[0]
    for i in range(1,len(pts)):
        for r in matchings(pts[1:i]+pts[i+1:]): yield ((a,pts[i]),)+r
def sig_of(m):
    s=[0]*n
    for a,b in m: s[a]=b; s[b]=a
    return tuple(s)
allsig=[sig_of(m) for m in matchings(list(range(n)))]; print('involutions:',len(allsig))
seen=set(); reps=[]
for s in allsig:
    if s in seen: continue
    orb={s}; fr=[s]
    while fr:
        nf=[]
        for t in fr:
            for g in gens:
                gi=[0]*n
                for i in range(n): gi[g[i]]=i
                u=tuple(g[t[gi[i]]] for i in range(n))   # g t g^-1
                if u not in orb: orb.add(u); nf.append(u)
        fr=nf
    seen|=orb; reps.append((s,len(orb)))
print('orbits of the row group on sigma:',len(reps),[o for _,o in reps])
import json; json.dump({'reps':[list(s) for s,_ in reps],'sizes':[o for _,o in reps]},open('sigma_reps.json','w'))
