# Structure of the octonion pencil where the simple-spectrum certificate fails (Codex's order-12 identity exceptions).
# For each g3 row with ss false (and, with a second argument K, the first K rows with ss true, as a comparison): dim of the common commutant {X : X Z_D = Z_D X, X Z_A = Z_A X} (8 when some member
# has simple spectrum), Z_D Z_A = Z_A Z_D?, and whether an orthogonal complex structure is suggested (commutant
# contains a skew element). Exact mod p.
import sys,random,json; sys.path.insert(0,'/home/user/tc/A33'); import thm34 as t34, numpy as np
from collections import Counter
random.seed(11); fl=t34.fl; fl.setp(t34.P); P=t34.P; D='/home/user/tc/A30/ex12/'
Hf=list(map(int,open(D+'h12.txt').read().split())); H=[Hf[i*12:(i+1)*12] for i in range(12)]
sigs=[list(map(int,l.split())) for l in open(D+'sig.txt') if l.strip()]
I12=np.eye(12,dtype=np.int64); I8=np.eye(8,dtype=np.int64)
def comm_eqs(A):  # rows of the linear map X -> XA - AX on vec(X) (row-major)
    return (np.kron(I8,A.T)-np.kron(A,I8))%P
t=Counter()
for line in open(sys.argv[1]):
    a=list(map(int,line.split())); s,Pm=a[0],a[1:]
    X=[[H[i][Pm[j]] for j in range(12)] for i in range(12)]
    F,_=fl.forms(X,sigs[s],I12)
    if fl.rank(t34.c2.gradients(F))<3: continue
    ss=t34.ss_cert(F)
    if ss:
        t['ss true seen']+=1
        if t['ss true seen']>int(sys.argv[2]) if len(sys.argv)>2 else True: continue
    ZD,ZA=F[1][4:,4:]%P,F[2][4:,4:]%P
    Kb=fl.kernel(np.vstack([comm_eqs(ZD),comm_eqs(ZA)]))
    skew=fl.rank([((np.array(x).reshape(8,8)-np.array(x).reshape(8,8).T)%P).ravel() for x in Kb])
    cm=not np.any((ZD@ZA-ZA@ZD)%P)
    fD=t34.charpoly(ZD); gD=len(t34.c2.ptrim(t34.c2.pgcd(fD,t34.deriv(fD))))-1
    t['ss=%s: commutant dim %d, skew part rank %d, commute=%s, deg gcd(f,f\') of Z_D=%d, comp=%s'%(ss,len(Kb),skew,cm,gD,t34.c2.comp(F))]+=1
print(json.dumps(dict(tally=dict(sorted(t.items()))),indent=0))
