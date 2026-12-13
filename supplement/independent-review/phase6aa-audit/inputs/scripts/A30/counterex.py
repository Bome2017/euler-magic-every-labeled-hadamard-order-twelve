# Labeling sigma_1, Pi=[2,0,4,7,1,6,5,11,3,9,10,8] at the identity frame: gradient rank 3 but condition 1 fails.
import sys,random,numpy as np
sys.path.insert(0,'.'); import flag as fl
from collections import Counter
D='/home/user/tc/A30/ex12/'; fl.setp(1000003); random.seed(3)
Hf=list(map(int,open(D+'h12.txt').read().split())); H=[Hf[i*12:(i+1)*12] for i in range(12)]
sig=[list(map(int,l.split())) for l in open(D+'sig.txt') if l.strip()][1]
Pm=[2,0,4,7,1,6,5,11,3,9,10,8]; X=[[H[i][Pm[j]] for j in range(12)] for i in range(12)]
print('regular',fl.pc.regular(X,sig))
for name,C in [('identity',np.eye(12,dtype=np.int64))]+[('random aligned %d'%i,fl.signed_perm(12)) for i in range(3)]:
    F,_=fl.forms(X,sig,C); g=fl.rank([M@fl.E%fl.P for M in F])
    c=Counter(fl.crit3(F,*fl.rand_root(F)) for _ in range(40)) if g==3 else {}
    print(name,'gradient rank',g,'crit3 over 40 roots',dict(c),'full tester',fl.flag_test(F) if g==3 else '-')
F,_=fl.forms(X,sig,np.eye(12,dtype=np.int64))
print('q-blocks of FD, FA:'); print(F[1][:4,:4]%fl.P); print(F[2][:4,:4]%fl.P)
