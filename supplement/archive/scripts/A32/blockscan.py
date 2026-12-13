import sys,random,json; sys.path.insert(0,'/home/user/tc/A32'); import blockcrit as bc, numpy as np
from collections import Counter
seed,n,N,M=map(int,sys.argv[1:5]); random.seed(seed); fl=bc.fl; fl.setp(bc.P)
def base():
    if n in fl.pc.bases: return random.choice(fl.pc.bases[n])
    return {28:fl.paley2(13),36:fl.paley2(17),44:fl.pc.paley1(43)}[n]
t=Counter(); k=0
while k<N:
    H=fl.pc.rand_equiv(base()); sig=fl.pc.rand_sig(n)
    if not fl.pc.regular(H,sig): continue
    k+=1; anyprop=False
    for C in [np.eye(n,dtype=np.int64)]+[fl.signed_perm(n) for _ in range(M-1)]:
        F,_=fl.forms(H,sig,C); o=bc.blockcheck(F)
        t['frames']+=1; t['g3']+=o['g3']; t['F2']+=o['F2']; t['F3']+=o['F3']; t['F3w (when F3 not certified)']+=o.get('F3w',0)
        t['proposition applies']+=o['prop']; anyprop|=o['prop']
        if o['prop']: t['  of which direct success']+=bc.cert2.direct(F,10)>0
    t['labelings with a frame where the proposition applies']+=anyprop
print(json.dumps(dict(seed=seed,n=n,labelings=N,frames_per=M,tally=dict(t))),flush=True)
