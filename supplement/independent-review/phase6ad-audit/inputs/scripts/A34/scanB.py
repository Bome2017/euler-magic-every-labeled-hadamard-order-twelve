# Theorem B versus Theorem 34.1 and Theorem 33.2 at identity and random signed-permutation frames; direct check.
# mode 'id' = identity frame only; 'mix' = identity + random signed permutations. Frames are listed when Theorem B
# applies and Theorem 34.1 does not, and any contradiction (a criterion applies, direct search fails) is reported.
import sys,random,json; sys.path.insert(0,'/home/user/tc/A34'); import thmB as tb, numpy as np
from collections import Counter
seed,n,N,M=map(int,sys.argv[1:5]); onlyx8=len(sys.argv)>5; random.seed(seed); fl=tb.fl; fl.setp(tb.P); t34=tb.t34
def base():
    if n in fl.pc.bases: return random.choice(fl.pc.bases[n])
    return {28:fl.paley2(13),36:fl.paley2(17),44:fl.pc.paley1(43)}[n]
t=Counter(); k=0; extra=[]
while k<N:
    H=fl.pc.rand_equiv(base()); sig=fl.pc.rand_sig(n)
    if not fl.pc.regular(H,sig): continue
    k+=1
    for fi,C in enumerate([np.eye(n,dtype=np.int64)]+[fl.signed_perm(n) for _ in range(M-1)]):
        F,_=fl.forms(H,sig,C); o=tb.thmB(F); t['frames']+=1
        if not o['g3']: t['g3 false']+=1; continue
        if onlyx8 and o['X8fin']: continue
        t['X8 not certified finite' if onlyx8 else 'g3 frames']+=1
        o34=t34.thm34(F); ss=o34['ss']; a34=(not o['comp']) and ss
        a33=(not o['comp']) and o['X8fin']; d=tb.c2.direct(F,10)>0
        key='comp=%s B=%s X8fin=%s ss=%s direct=%s'%(o['comp'],o['Bfin'],o['X8fin'],ss,d); t[key]+=1
        t['B applies']+=o['applies']; t['34.1 applies']+=a34; t['33.2 applies']+=a33
        if o['applies'] and not a34: t['B applies, 34.1 does not']+=1; extra.append(dict(k=k,frame=fi,o=o,ss=ss))
        if a34 and not o['applies']: t['34.1 applies, B does not']+=1
        if (o['applies'] or a34 or a33) and not d: t['CONTRADICTION']+=1
print(json.dumps(dict(seed=seed,n=n,labelings=N,frames_per=M,tally=dict(sorted(t.items())))),flush=True)
for x in extra[:20]: print(json.dumps(x))
