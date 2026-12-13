# Negative control: Codex's exact list of 126,784 order-12 identity-frame exceptions (audit 88472ba). Theorem 33.2
# predicts each row is gradient-deficient, compressed, or has X8 not finite. Any row certified g3, not comp, x8fin
# would contradict Theorem 33.2 or Codex's obstruction ledger.
import sys,random,json; sys.path.insert(0,'/home/user/tc/A32'); import cert2 as c2, numpy as np
from collections import Counter
random.seed(5); c2.setp(); fl=c2.fl; D='/home/user/tc/A30/ex12/'
Hf=list(map(int,open(D+'h12.txt').read().split())); H=[Hf[i*12:(i+1)*12] for i in range(12)]
sigs=[list(map(int,l.split())) for l in open(D+'sig.txt') if l.strip()]
t=Counter(); I12=np.eye(12,dtype=np.int64)
for line in open(sys.argv[1] if len(sys.argv)>1 else 'codex/exceptions.txt'):
    a=list(map(int,line.split())); s,Pm=a[0],a[1:]
    X=[[H[i][Pm[j]] for j in range(12)] for i in range(12)]
    F,_=fl.forms(X,sigs[s],I12); c=c2.certify2(F)
    t[json.dumps(c,sort_keys=True)]+=1
print(json.dumps(dict(rows=sum(t.values()),tally=dict(t))))
