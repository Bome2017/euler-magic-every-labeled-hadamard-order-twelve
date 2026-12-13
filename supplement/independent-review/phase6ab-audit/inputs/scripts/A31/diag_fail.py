# Replays exp_frames.py (same seed, same RNG order) and analyses each aligned frame that C1 did not certify.
import sys,json,random,time,numpy as np
sys.path.insert(0,'/home/user/tc/A30/flag'); sys.path.insert(0,'/home/user/tc/A31'); import flag as fl, cert
P=cert.P; seed,n,N,naligned=map(int,sys.argv[1:5]); random.seed(seed); fl.setp(P)
def base(n):
    if n in fl.pc.bases: return random.choice(fl.pc.bases[n])
    return {28:fl.paley2(13),36:fl.paley2(17),44:fl.pc.paley1(43)}[n]
def block_perturb(n):
    B=np.zeros((n,n),dtype=np.int64); fl.pc.p=P
    B[:4,:4]=fl.pc.rand_orth(4)
    for s in range(4,n,8): B[s:s+8,s:s+8]=fl.pc.rand_orth(8)
    return B
def isscalar(M): return bool(np.all((M-M[0,0]*np.eye(len(M),dtype=np.int64))%P==0))
k=0
while k<N:
    H=fl.pc.rand_equiv(base(n)); sig=fl.pc.rand_sig(n)
    if not fl.pc.regular(H,sig): continue
    k+=1
    frames=[np.eye(n,dtype=np.int64)]+[fl.signed_perm(n) for _ in range(naligned-1)]
    for fi,C in enumerate(frames):
        F,_=fl.forms(H,sig,C); o=cert.certify(F,Nmax=22)
        ok=o['grad_rank']==3 and o.get('X8Y9') is not None
        if not ok:
            Cp=C@block_perturb(n)%P; Fp,_=fl.forms(H,sig,Cp); op=cert.certify(Fp,Nmax=22)
            st=random.getstate()
            rec=dict(labeling=k,frame=fi,grad_rank=o['grad_rank'],
                     perturbed_ok=op['grad_rank']==3 and op.get('X8Y9') is not None,
                     qblock_scalar=[isscalar(M[:4,:4]%P) for M in F],
                     qu_offdiag_zero=[bool(np.all(M[:4,4:]%P==0)) for M in F])
            if o['grad_rank']==3:
                d=cert.certify(F,Nmax=30,which=('X8Y9','X7Y8','X6','X7','X8'))
                rec.update({w:d.get(w) for w in ('X8Y9','X7Y8','X6','X7','X8')})
            # direct flag: criterion 32.3 at 30 random roots
            outs=[]
            for t in range(30):
                try:
                    v,R=fl.rand_root(F); outs.append(fl.crit3(F,v,R))
                except Exception as ex: outs.append('err:'+type(ex).__name__); break
            from collections import Counter
            rec['crit3']=dict(Counter(outs))
            random.setstate(st)
            print(json.dumps(rec),flush=True)
