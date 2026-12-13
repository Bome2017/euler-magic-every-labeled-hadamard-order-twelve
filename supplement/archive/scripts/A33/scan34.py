# Targeted comparison at aligned frames: Theorem 34.1 vs Proposition 33.4 vs direct Criterion 32.3.
# Also tests Lemma 34.3 (ss <=> R6_u finite): reports any frame where exactly one of the two certificates succeeds.
import sys,random,json; sys.path.insert(0,'/home/user/tc/A33'); import thm34 as t34, numpy as np
from collections import Counter
seed,n,N,M=map(int,sys.argv[1:5]); only_f2fail=len(sys.argv)>5 and sys.argv[5]=='f2fail'
random.seed(seed); fl=t34.fl; fl.setp(t34.P)
def base():
    if n in fl.pc.bases: return random.choice(fl.pc.bases[n])
    return {28:fl.paley2(13),36:fl.paley2(17),44:fl.pc.paley1(43)}[n]
t=Counter(); k=0; odd=[]
while k<N:
    H=fl.pc.rand_equiv(base()); sig=fl.pc.rand_sig(n)
    if not fl.pc.regular(H,sig): continue
    k+=1; any34=False
    for C in [np.eye(n,dtype=np.int64)]+[fl.signed_perm(n) for _ in range(M-1)]:
        F,_=fl.forms(H,sig,C)
        if only_f2fail and t34.bc.F2(F): continue
        o=t34.thm34(F); t['frames']+=1
        if not o['g3']: t['g3 false']+=1; continue
        d=t34.c2.direct(F,10)>0
        t['ss=%s r6fin=%s'%(o['ss'],o['r6fin'])]+=1
        if o['ss']!=o['r6fin']: odd.append(dict(k=k,o=o))
        t['comp=%s'%o['comp']]+=1
        t['F2=%s'%o['F2']]+=1
        t['theorem 34.1 applies']+=o['applies']; any34|=o['applies']
        if o['applies']: t['  applies, direct success']+=d
        else: t['  does not apply, direct success']+=d
        if o['applies'] and not o['F2']: t['  applies where F2 fails']+=1
        if o['applies'] and not d: t['CONTRADICTION']+=1
    t['labelings with a frame where theorem 34.1 applies']+=any34
print(json.dumps(dict(seed=seed,n=n,labelings=N,frames_per=M,f2fail_only=only_f2fail,tally=dict(sorted(t.items())),ss_r6_disagree=len(odd))),flush=True)
for x in odd: print(json.dumps(x))
