# Negative control: Codex's 126,784 order-12 identity exceptions. Theorem B must never apply; Theorem A predicts that
# conditions (1),(2) fail at every root exactly in the compressed rows.
import sys,random,json; sys.path.insert(0,'/home/user/tc/A34'); import thmB as tb, numpy as np
from collections import Counter
random.seed(21); fl=tb.fl; fl.setp(tb.P); D='/home/user/tc/A30/ex12/'
Hf=list(map(int,open(D+'h12.txt').read().split())); H=[Hf[i*12:(i+1)*12] for i in range(12)]
sigs=[list(map(int,l.split())) for l in open(D+'sig.txt') if l.strip()]
t=Counter(); I12=np.eye(12,dtype=np.int64)
for line in open(sys.argv[1]):
    a=list(map(int,line.split())); s,Pm=a[0],a[1:]
    X=[[H[i][Pm[j]] for j in range(12)] for i in range(12)]
    F,_=fl.forms(X,sigs[s],I12)
    if fl.rank(tb.c2.gradients(F))<3: t['g3 false']+=1; continue
    o=tb.thmB(F); a12=[tb.thmA_root(F)[0] for _ in range(3)]
    o['(1)(2) at 3 random roots']='all' if all(a12) else ('none' if not any(a12) else 'some')
    t[json.dumps({k:o[k] for k in ('comp','Bfin','X8fin','applies','(1)(2) at 3 random roots')},sort_keys=True)]+=1
print(json.dumps(dict(rows=sum(t.values()),tally=dict(t))))
