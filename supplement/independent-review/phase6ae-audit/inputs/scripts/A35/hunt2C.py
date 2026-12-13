# Replay of scripts/A34/hunt2B.py (same seed, same random-number consumption) that keeps EVERY non-compressed
# ss-false frame, with its labeling (s, Pm), frame C and the number of successful roots out of 10.
# Second targeted search: the 440 order-12 exception rows with independent gradients and an everywhere-degenerate
# octonion pencil, moved to nearby frames that keep the quaternion/octonion block split (signed permutations within
# coordinates 0-3 and within 4-11). Looks for non-compressed frames with no simple-spectrum member (outside Theorem 34.1)
# and records Theorem B and direct success there.
import sys,random,json; sys.path.insert(0,'/home/user/tc/A34'); import thmB as tb, numpy as np
from collections import Counter
random.seed(int(sys.argv[2])); M=int(sys.argv[3]); fl=tb.fl; fl.setp(tb.P); t34=tb.t34; D='/home/user/tc/A30/ex12/'; P=tb.P
Hf=list(map(int,open(D+'h12.txt').read().split())); H=[Hf[i*12:(i+1)*12] for i in range(12)]
sigs=[list(map(int,l.split())) for l in open(D+'sig.txt') if l.strip()]
def block_perm():
    p=list(range(4)); q=list(range(4,12)); random.shuffle(p); random.shuffle(q); Pm=p+q
    C=np.zeros((12,12),dtype=np.int64)
    for i in range(12): C[Pm[i],i]=random.choice((1,P-1))
    return C
t=Counter(); found=[]
for li,line in enumerate(open(sys.argv[1])):
    a=list(map(int,line.split())); s,Pm=a[0],a[1:]
    X=[[H[i][Pm[j]] for j in range(12)] for i in range(12)]
    F,_=fl.forms(X,sigs[s],np.eye(12,dtype=np.int64))
    if fl.rank(tb.c2.gradients(F))<3 or t34.ss_cert(F): continue
    t['seed rows (identity: g3, no simple-spectrum member)']+=1
    for _ in range(M):
        C=block_perm(); F,_=fl.forms(X,sigs[s],C)
        if fl.rank(tb.c2.gradients(F))<3: t['g3 false']+=1; continue
        if t34.ss_cert(F): t['ss true']+=1; continue
        o=tb.thmB(F); dn=tb.c2.direct(F,10); d=dn>0
        t['ss=False comp=%s B=%s X8fin=%s direct=%s'%(o['comp'],o['Bfin'],o['X8fin'],d)]+=1
        if o['applies'] and not d: t['CONTRADICTION']+=1
        if not o['comp']: found.append(dict(row=li,s=s,Pm=Pm,C=C.tolist(),o=o,direct=dn))
print(json.dumps(dict(tally=dict(sorted(t.items())))),flush=True)
for x in found: print(json.dumps(x))
