# Checks of the criterion and of ChatGPT's counts.
import sys, itertools, numpy as np, sympy as sp
sys.path.insert(0,'/home/user/tc/A28'); sys.path.insert(0,'/home/user/tc/A27'); sys.path.insert(0,'/home/user/tc')
from crit import *
T=np.load('pass_table.npy'); N=all_patterns(); data=[fG(N,E) for E in LAM]
rng=np.random.default_rng(3)
# (1) f, G from patterns agree with direct computation from an actual labeled Hadamard matrix (cont.block_data)
import types
from hadgen import paley1, paley2
src=open('/home/user/tc/A27/cont.py').read().split('rng=np.random.default_rng(13)')[0].replace('from sample import rand_label, good_sets\n','')
cont=types.ModuleType('cont'); exec(src,cont.__dict__)
def rand_label(H0,rng):
    n=len(H0); r=rng.permutation(n); c=rng.permutation(n)
    H=(H0[r][:,c]*rng.choice([-1,1],n)[:,None]*rng.choice([-1,1],n)[None,:]).astype(np.int64)
    p=rng.permutation(n); sig=np.empty(n,dtype=np.int64)
    for j in range(0,n,2): sig[p[j]]=p[j+1]; sig[p[j+1]]=p[j]
    return H,sig
H0=paley1(11).astype(np.int64); mism=0
for t in range(200):
    H,sig=rand_label(H0,rng); I=sorted(rng.choice(12,4,replace=False).tolist())
    ND=np.array([[H[I[a],I[b]]*H[I[b],I[b]] for b in range(4)] for a in range(4)])
    NA=np.array([[H[I[a],sig[I[b]]]*H[I[b],sig[I[b]]] for b in range(4)] for a in range(4)])
    for li,E in enumerate(LAM):
        (fD_,GD_),(fA_,GA_)=cont.block_data(H,sig,I,E)
        fD,GD=data[li][0][pidx(ND)],data[li][1][pidx(ND)]; fA,GA=data[li][0][pidx(NA)],data[li][1][pidx(NA)]
        mism+=not (list(fD)==fD_ and GD.tolist()==GD_ and list(fA)==fA_ and GA.tolist()==GA_)
print('(1) f, G from unit-diagonal patterns = direct computation from H on 400 (labeling, 4-set, orientation) cases; mismatches:',mism)
# (2) criterion agrees with the exact sympy solve of note 29 (cont.solvable) on random pairs
agree=0; tot=0; npass=0
for t in range(400):
    p,q=int(rng.integers(4096)),int(rng.integers(4096))
    s=any(cont.solvable(((list(data[li][0][p]),data[li][1][p].tolist()),(list(data[li][0][q]),data[li][1][q].tolist()))) for li in range(2))
    agree+=(s==T[p,q]); tot+=1; npass+=s
print('(2) criterion vs exact sympy solve: agree on %d of %d random pairs (%d solvable)'%(agree,tot,npass))
# (3) every signed-permutation-good pair (phase 6x masks) is continuous-good
M=np.load('/home/user/tc/A27/S_masks.npy'); P16=((np.arange(1<<16)[:,None]>>np.arange(16))&1); P16=(1-2*P16).reshape(-1,4,4)
nidx=np.zeros(1<<16,dtype=np.int64)
for k in range(1<<16):
    Pm=P16[k]; nidx[k]=pidx(Pm*np.diag(Pm)[None,:])
nz=np.where((M!=0).any(1))[0]; bad=0; cnt=0
for a in nz[::7]:
    good_b=nz[(M[nz]&M[a]).any(1)]
    cnt+=len(good_b); bad+=(~T[nidx[a],nidx[good_b]]).sum()
print('(3) signed-permutation-good pairs that fail the continuous criterion: %d of %d sampled'%(bad,cnt))
# (4) ChatGPT: sigma-invariant 4-set, unit-diagonal H[I,I] (4096 patterns), local sigma = (1,0,3,2)
sl=[1,0,3,2]; c=0
for k in range(4096):
    A=N[k]; NA=np.array([[A[a,sl[b]]*A[b,sl[b]] for b in range(4)] for a in range(4)]); c+=T[k,pidx(NA)]
print('(4) sigma-invariant 4-sets: unit-diagonal patterns admitting a continuous distinguished frame: %d of 4096'%c)
# (5) Ramsey classes
sym=[k for k in range(4096) if (N[k]==N[k].T).all()]; anti=[k for k in range(4096) if (N[k]+N[k].T==2*np.eye(4)).all()]
for nm,X,Y in (('sym/sym',sym,sym),('sym/anti',sym,anti),('anti/sym',anti,sym),('anti/anti',anti,anti)):
    print('(5) %s: %d of %d pass'%(nm,T[np.ix_(X,Y)].sum(),len(X)*len(Y)))
cp=pidx(np.ones((4,4),dtype=np.int64)); cm=pidx(2*np.eye(4,dtype=np.int64)-1)
print('(5) constant first mark (+ and -) with any symmetric second: %d and %d of 64 pass'%(T[cp,sym].sum(),T[cm,sym].sum()))
for li in range(2):
    print('    orientation %d: f(const+) = %s, G(const+) = %s ; f(const-) = %s, G(const-) diag = %s ; max |f| over symmetric patterns = %d'%(li,data[li][0][cp].tolist(),data[li][1][cp].tolist(),data[li][0][cm].tolist(),np.diag(data[li][1][cm]).tolist(),np.abs(data[li][0][sym]).max()))
