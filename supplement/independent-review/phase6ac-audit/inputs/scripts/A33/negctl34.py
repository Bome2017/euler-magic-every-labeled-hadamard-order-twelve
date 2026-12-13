# Negative control: Codex's 126,784 order-12 identity-frame exceptions (audit 88472ba). Each is a failing frame, so
# Theorem 34.1 must never apply. Only g3 rows need the full check; g3-false rows are excluded by F1.
import sys,random,json; sys.path.insert(0,'/home/user/tc/A33'); import thm34 as t34, numpy as np
from collections import Counter
random.seed(7); fl=t34.fl; fl.setp(t34.P); D='/home/user/tc/A30/ex12/'
Hf=list(map(int,open(D+'h12.txt').read().split())); H=[Hf[i*12:(i+1)*12] for i in range(12)]
sigs=[list(map(int,l.split())) for l in open(D+'sig.txt') if l.strip()]
t=Counter(); I12=np.eye(12,dtype=np.int64)
for line in open(sys.argv[1]):
    a=list(map(int,line.split())); s,Pm=a[0],a[1:]
    X=[[H[i][Pm[j]] for j in range(12)] for i in range(12)]
    F,_=fl.forms(X,sigs[s],I12)
    if fl.rank(t34.c2.gradients(F))<3: t['g3 false']+=1; continue
    o=t34.thm34(F); t[json.dumps({k:o[k] for k in ('comp','ss','r6fin','F2','applies')},sort_keys=True)]+=1
print(json.dumps(dict(rows=sum(t.values()),tally=dict(t))))
