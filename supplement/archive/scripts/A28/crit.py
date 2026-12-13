# Phase 6y. Exact criterion for a continuous distinguished frame on a coordinate 4-set (ChatGPT's, checked here).
# Data per mark J: the unit-diagonal pattern N_J[i',i] = Y_{i',Ji} Y_{i,Ji} (column signs of H do not enter: every term
# carries t_{Ji}^2). For an orthonormal basis E_1..E_3 of Lambda+ or Lambda-, f_J,b = tr(E_b N_J) and
# G_J,bc = sum_i (E_b N_J)_ii (E_c N_J)_ii. A distinguished u3 = sum c_b E_b exists iff some c != 0 has c.f_D = c.f_A = 0
# and G_D c || c, G_A c || c, iff dim W_inf < 3 (W_0 = span(f_D, f_A, im[G_D,G_A]), W_{j+1} = W_j + G_D W_j + G_A W_j).
import sys, itertools, numpy as np
sys.path.insert(0,'/home/user/tc/A26'); import osc
L=[np.array(M,dtype=np.int64) for M in osc.Lq]; Dm=np.diag([1,1,1,-1])
LAM=[np.array(L),np.array([Dm@M@Dm for M in L])]
OFF=[(r,c) for r in range(4) for c in range(4) if r!=c]
def all_patterns():
    N=np.ones((4096,4,4),dtype=np.int64)
    for k,(r,c) in enumerate(OFF): N[:,r,c]=1-2*((np.arange(4096)>>k)&1)
    return N
def pidx(N): return int(sum(((1-N[r,c])//2)<<k for k,(r,c) in enumerate(OFF)))
def fG(N,E):
    EN=np.einsum('bij,Njk->Nbik',E,N)          # (E_b N)
    f=np.einsum('Nbii->Nb',EN)
    d=np.einsum('Nbii->Nbi',EN)
    G=np.einsum('Nbi,Nci->Nbc',d,d)
    return f,G
def crossv(a,b): return np.cross(a,b)
def passes(fD,GD,fA,GA):
    """vectorised exact test over leading axis; returns bool array"""
    C=GD@GA-GA@GD
    c=np.stack([C[:,2,1],C[:,0,2],C[:,1,0]],1)
    nz=(c!=0).any(1)
    mv=lambda G,v: np.einsum('Nij,Nj->Ni',G,v)
    ok_nz=((c*fD).sum(1)==0)&((c*fA).sum(1)==0)&(crossv(mv(GD,c),c)==0).all(1)&(crossv(mv(GA,c),c)==0).all(1)
    res=np.zeros(len(fD),dtype=bool); res[nz]=ok_nz[nz]
    z=np.where(~nz)[0]
    if len(z):
        V=[fD[z],fA[z]]
        for G in (GD[z],GA[z]):
            V+=[mv(G,fD[z]),mv(G,fA[z])]
        for G1 in (GD[z],GA[z]):
            for G2 in (GD[z],GA[z]):
                V+=[mv(G1,mv(G2,fD[z])),mv(G1,mv(G2,fA[z]))]
        V=np.stack(V,1)                       # (m,14,3), entries well inside int64
        rank3=np.zeros(len(z),dtype=bool)
        for a,b in itertools.combinations(range(14),2):
            nrm=crossv(V[:,a],V[:,b])
            rank3|=(np.einsum('Nkj,Nj->Nk',V,nrm)!=0).any(1)
        res[z]=~rank3
    return res
