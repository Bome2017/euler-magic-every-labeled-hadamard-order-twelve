# C1 certificate (cert.py) at aligned frames and at rational block-preserving perturbations, random regular labelings.
import sys,json,random,time,numpy as np
sys.path.insert(0,'/home/user/tc/A30/flag'); sys.path.insert(0,'/home/user/tc/A31'); import flag as fl, cert
from collections import Counter
P=cert.P; seed,n,N,naligned=map(int,sys.argv[1:5]); random.seed(seed); fl.setp(P)
def base(n):
    if n in fl.pc.bases: return random.choice(fl.pc.bases[n])
    return {28:fl.paley2(13),36:fl.paley2(17),44:fl.pc.paley1(43)}[n]
def block_perturb(n):
    """diag(Rq, R_1..R_k): products of reflections in random vectors mod P inside each block (p-integral rational)"""
    B=np.zeros((n,n),dtype=np.int64); fl.pc.p=P
    B[:4,:4]=fl.pc.rand_orth(4)
    for s in range(4,n,8): B[s:s+8,s:s+8]=fl.pc.rand_orth(8)
    return B
tally=Counter(); per=[]; t0=time.time(); k=0
while k<N:
    H=fl.pc.rand_equiv(base(n)); sig=fl.pc.rand_sig(n)
    if not fl.pc.regular(H,sig): tally['skipped singular']+=1; continue
    k+=1; rec={'aligned':[], 'perturbed':[]}
    frames=[np.eye(n,dtype=np.int64)]+[fl.signed_perm(n) for _ in range(naligned-1)]
    for C in frames:
        F,_=fl.forms(H,sig,C); o=cert.certify(F,Nmax=22)
        ok=o['grad_rank']==3 and o.get('X8Y9') is not None; rec['aligned'].append(ok)
        if not ok:
            Cp=C@block_perturb(n)%P; Fp,_=fl.forms(H,sig,Cp); op=cert.certify(Fp,Nmax=22)
            rec['perturbed'].append(op['grad_rank']==3 and op.get('X8Y9') is not None)
    tally['labelings']+=1; tally['aligned frames tested']+=len(frames); tally['aligned frames certified']+=sum(rec['aligned'])
    tally['identity frame certified']+=rec['aligned'][0]
    tally['labelings with a certified aligned frame']+=any(rec['aligned'])
    tally['failed aligned frames']+=len(rec['perturbed']); tally['failed aligned frames fixed by one block perturbation']+=sum(rec['perturbed'])
print(json.dumps(dict(seed=seed,n=n,labelings=N,aligned_per_labeling=naligned,time=round(time.time()-t0),tally=dict(tally))),flush=True)
