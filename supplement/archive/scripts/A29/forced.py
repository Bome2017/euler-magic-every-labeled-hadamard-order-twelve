# Experimental: no forced comparison in so(n) at random regular labelings of orders 12 and 20 (exact integer Gram determinants).
import numpy as np, random, sys, json, itertools
sys.argv=[sys.argv[0]]+sys.argv[1:]
import importlib.util
spec=importlib.util.spec_from_file_location('pc','/home/user/tc/A29/work/pencil.py'); pc=importlib.util.module_from_spec(spec)
saved=sys.argv; sys.argv=['x','0']; spec.loader.exec_module(pc); sys.argv=saved
random.seed(int(sys.argv[1])); n=int(sys.argv[2]); trials=int(sys.argv[3])
tot=0; forced_total=0; labs=0
while labs<trials:
    H0=random.choice(pc.bases[n]); H=np.array(pc.rand_equiv(H0),dtype=np.int64); sig=pc.rand_sig(n)
    if not pc.regular(H.tolist(),sig): continue
    labs+=1
    MD=H*np.diag(H)[None,:]; MA=H[:,sig]*np.array([H[j,sig[j]] for j in range(n)])[None,:]
    FD=MD.T-MD; FA=MA.T-MA
    iu=np.triu_indices(n,1)
    fD=FD[iu]; fA=FA[iu]
    # phi_{au}: coefficient on edge (i,j): [i==a] H_au H_ju - [j==a] H_au H_iu
    I,J=iu; Phi=np.zeros((n*n,len(I)),dtype=np.int64)
    for a in range(n):
        for u in range(n):
            v=np.zeros(len(I),dtype=np.int64)
            v+=np.where(I==a,H[a,u]*H[J,u],0); v-=np.where(J==a,H[a,u]*H[I,u],0)
            Phi[a*n+u]=v
    gDD,gAA,gDA=fD@fD,fA@fA,fD@fA
    PD=Phi@fD; PA=Phi@fA; PP=Phi@Phi.T
    a_,b_=np.triu_indices(n*n,1)
    dD=PD[a_]-PD[b_]; dA=PA[a_]-PA[b_]; dd=PP[a_,a_]+PP[b_,b_]-2*PP[a_,b_]
    G=np.array([[gDD,gDA],[gDA,gAA]],dtype=object)
    det=(gDD*(gAA*dd-dA*dA)-gDA*(gDA*dd-dA*dD)+dD*(gDA*dA-gAA*dD))
    f=int(np.sum(det==0)); forced_total+=f; tot+=len(det)
    print(json.dumps(dict(n=n,lab=labs,pairs=len(det),forced=f)),flush=True)
print('SUMMARY n',n,'labelings',labs,'pairs',tot,'forced',forced_total)
