import sys,json,random,numpy as np
sys.path.insert(0,'/home/user/tc/A30/flag'); import flag as fl
H=[list(map(int,open('h12.txt').read().split()))[i*12:(i+1)*12] for i in range(12)]
sigs=[list(map(int,l.split())) for l in open('sig.txt') if l.strip()]
si=int(sys.argv[1]); fname=sys.argv[2]; nmax=int(sys.argv[3])
random.seed(3); fl.setp(1000003)
rows=[list(map(int,l.split())) for l in open(fname)][:nmax]
from collections import Counter
agg=Counter()
for Pm in rows:
    X=[[H[i][Pm[j]] for j in range(12)] for i in range(12)]; sig=sigs[si]
    assert fl.pc.regular(X,sig)
    r={}
    for kind in ('identity','aligned','random'):
        res=[]
        for t in range(5):
            C=np.eye(12,dtype=np.int64) if kind=='identity' else (fl.signed_perm(12) if kind=='aligned' else fl.rand_orth(12))
            F,_=fl.forms(X,sig,C); o,_,st=fl.flag_test(F,tries=8); res.append(o)
            if not o: agg[(kind,tuple(sorted(set(st))))]+=1
        r[kind]=sum(res)
    print(Pm, r, flush=True)
print(agg)
