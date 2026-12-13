# Targeted search for frames where Theorem 34.1 cannot apply because the octonion pencil is everywhere degenerate
# (no simple-spectrum member) while the frame is not compressed: labelings taken from Codex's order-12 exception list
# (structured Z_D, Z_A), each at the identity and at M random signed-permutation frames. Theorem B and direct test.
import sys,random,json; sys.path.insert(0,'/home/user/tc/A34'); import thmB as tb, numpy as np
from collections import Counter
seed,stride,M=map(int,sys.argv[2:5]); random.seed(seed); fl=tb.fl; fl.setp(tb.P); t34=tb.t34; D='/home/user/tc/A30/ex12/'
Hf=list(map(int,open(D+'h12.txt').read().split())); H=[Hf[i*12:(i+1)*12] for i in range(12)]
sigs=[list(map(int,l.split())) for l in open(D+'sig.txt') if l.strip()]
t=Counter(); found=[]
for li,line in enumerate(open(sys.argv[1])):
    if li%stride: continue
    a=list(map(int,line.split())); s,Pm=a[0],a[1:]
    X=[[H[i][Pm[j]] for j in range(12)] for i in range(12)]
    for fi,C in enumerate([np.eye(12,dtype=np.int64)]+[fl.signed_perm(12) for _ in range(M)]):
        F,_=fl.forms(X,sigs[s],C%tb.P)
        if fl.rank(tb.c2.gradients(F))<3: t['g3 false']+=1; continue
        ss=t34.ss_cert(F)
        if ss: t['ss true']+=1; continue
        o=tb.thmB(F); d=tb.c2.direct(F,10)>0
        key='ss=False frame=%s comp=%s B=%s X8fin=%s direct=%s'%('identity' if fi==0 else 'other',o['comp'],o['Bfin'],o['X8fin'],d); t[key]+=1
        if o['applies'] and not d: t['CONTRADICTION']+=1
        if not o['comp'] and fi>0 and len(found)<10: found.append(dict(row=li,frame=fi,C=(C%tb.P).tolist(),o=o,direct=d))
print(json.dumps(dict(seed=seed,stride=stride,M=M,tally=dict(sorted(t.items())))),flush=True)
for x in found: print(json.dumps(x))
