# Cross-check of the census's regularity counts: Python's pencil.regular on random reduced inputs (H Pi, sigma_rep).
import sys,random; 
# regular() copied verbatim from A29/work/pencil.py:
def regular(H,sig):
    n=len(H)
    MD=[[H[i][j]*H[j][j] for j in range(n)] for i in range(n)]; MA=[[H[i][sig[j]]*H[j][sig[j]] for j in range(n)] for i in range(n)]
    fD=[MD[j][i]-MD[i][j] for i in range(n) for j in range(i+1,n)]; fA=[MA[j][i]-MA[i][j] for i in range(n) for j in range(i+1,n)]
    g=lambda u,v: sum(a*b for a,b in zip(u,v))
    return g(fD,fD)*g(fA,fA)-g(fD,fA)**2!=0
class pc: regular=staticmethod(regular)
D='/home/user/tc/A30/ex12/'
Hf=list(map(int,open(D+'h12.txt').read().split())); H=[Hf[i*12:(i+1)*12] for i in range(12)]
sigs=[list(map(int,l.split())) for l in open(D+'sig.txt') if l.strip()]
random.seed(int(sys.argv[1])); N=int(sys.argv[2]); bad=0
for si,s in enumerate(sigs):
    for _ in range(N):
        P=list(range(12)); random.shuffle(P); X=[[H[i][P[j]] for j in range(12)] for i in range(12)]
        bad+= not pc.regular(X,s)
print('sigma reps',len(sigs),'random Pi per rep',N,'nonregular found',bad)
