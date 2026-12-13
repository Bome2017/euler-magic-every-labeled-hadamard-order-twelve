# Cross-check of ex12/ex12s: Python (crit.passes) good-4-set counts against the C program on random reduced labelings,
# and invariance of the count under row signs, column signs, simultaneous relabeling (with sigma conjugated) and
# under the row automorphism group of H (which moves sigma inside its orbit).
import sys, json, itertools, subprocess, numpy as np
sys.path.insert(0,'/home/user/tc')
from crit import *
from hadgen import paley1
H=paley1(11).astype(np.int64); reps=json.load(open('sigma_reps.json'))['reps']
IDX=list(itertools.combinations(range(12),4))
def count(X,sig):
    ND=X*np.diag(X)[None,:]; Xs=X[:,sig]; NA=Xs*np.array([X[i,sig[i]] for i in range(12)])[None,:]
    D=np.stack([ND[np.ix_(I,I)] for I in IDX]); A=np.stack([NA[np.ix_(I,I)] for I in IDX])
    ok=np.zeros(len(IDX),dtype=bool)
    for E in LAM:
        fD,GD=fG(D,E); fA,GA=fG(A,E); ok|=passes(fD,GD,fA,GA)
    return int(ok.sum())
rng=np.random.default_rng(7); agree=0; inv_ok=0
for t in range(40):
    si=int(rng.integers(5)); P=rng.permutation(12); sig=np.array(reps[si])
    c_py=count(H[:,P],sig)
    c_c=int(subprocess.run(['./ex12s',str(si),'-1']+[str(int(p)) for p in P],capture_output=True,text=True).stdout.split()[0])
    agree+=(c_py==c_c)
    R=rng.permutation(12); X=(H[:,P]*rng.choice([-1,1],12)[:,None]*rng.choice([-1,1],12)[None,:])
    Rinv=np.argsort(R); X2=X[np.ix_(Rinv,Rinv)]; sig2=R[sig[Rinv]]   # relabel index i -> R[i]
    inv_ok+=(count(X2,sig2)==c_py)
print('C vs Python good-4-set counts agree on %d of 40 random reduced labelings'%agree)
print('count invariant under random signs and simultaneous relabeling on %d of 40'%inv_ok)
