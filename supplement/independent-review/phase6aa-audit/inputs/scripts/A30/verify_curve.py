# Independent check of the degree-8 rational curve for omission 85 (from mixed_polar_flag_order12.py, dumped to curve.json).
# Own Cayley-Dickson code and own form construction; exact integers. Polynomial identities of degree <= 16 are checked at
# 17 integer points (enough for identically zero); XX^T = 12|q|^2 I checked at the same points; then Target C quantities
# F, Delta at t = 10^-k exactly.
import json, sys
from fractions import Fraction as Fr
from math import lcm, gcd
sys.set_int_max_str_digits(0)
d=json.load(open('/home/user/tc/A30/work/curve.json'))
H=d['H']; sig=d['sig']; n=12
C=[[Fr(x) for x in r] for r in d['C']]; Cnum=d['Cnum']; Cden=d['Cden']
def conj(x): return [x[0]]+[-t for t in x[1:]]
def mul(x,y):
    if len(x)==1: return [x[0]*y[0]]
    h=len(x)//2; a,b,c,e=x[:h],x[h:],y[:h],y[h:]
    return [s-t for s,t in zip(mul(a,c),mul(conj(e),b))]+[s+t for s,t in zip(mul(e,a),mul(b,conj(c)))]
def Lmats(m):
    E=[[1 if i==j else 0 for i in range(m)] for j in range(m)]
    return [[[mul(E[b],E[j])[i] for j in range(m)] for i in range(m)] for b in range(m)]
L4,L8=Lmats(4),Lmats(8)
def mm(A,B): Bt=list(zip(*B)); return [[sum(a*b for a,b in zip(r,c)) for c in Bt] for r in A]
T=lambda A:[list(r) for r in zip(*A)]
assert mm(C,T(C))==[[Fr(int(i==j)) for j in range(n)] for i in range(n)]
den=lcm(*[x.denominator for r in C for x in r]); Ci=[[int(x*den) for x in r] for r in C]   # integral, = den*C
gens=[]
for b in range(12):
    B=[[0]*n for _ in range(n)]
    if b<4:
        for i in range(4):
            for j in range(4): B[i][j]=L4[b][i][j]
    else:
        for i in range(8):
            for j in range(8): B[4+i][4+j]=L8[b-4][i][j]
    gens.append(mm(mm(mm(Ci,B),T(Ci)),H))   # = den^2 * C B C^T H
assert all(len(r)==12 for r in Cnum) and len(Cnum)==9
deg=max(i for i,r in enumerate(Cnum) if any(r)); print('curve degree',deg)
def point(t):   # t rational
    w=[sum(Cnum[k][b]*t**k for k in range(9)) for b in range(12)]
    return w
def X_of(w): return [[sum(w[b]*gens[b][i][j] for b in range(12)) for j in range(n)] for i in range(n)]
ok=True
SKIP=len(sys.argv)>1
for t in ([] if SKIP else range(17)):
    w=point(t); q2=sum(x*x for x in w[:4]); u2=sum(x*x for x in w[4:])
    X=X_of(w); g=12*q2*den**4
    c1=(q2==u2); c2=(sum(X[i][i]**2 for i in range(n))==g); c3=(sum(X[i][sig[i]]**2 for i in range(n))==g)
    c4=(mm(X,T(X))==[[g*(i==j) for j in range(n)] for i in range(n)])
    ok&=c1 and c2 and c3 and c4
    if t<3: print('t',t,'F0',c1,'diag',c2,'sigma',c3,'XX^T',c4,flush=True)
print('identities at 17 points:',ok if not SKIP else 'skipped (see first run)')
w0=point(0); s=w0[0]; assert w0==[s*x for x in [1,0,0,0,1,0,0,0,0,0,0,0]] and s!=0
print('base: Cnum(0) =',s,'* e  (X(0) proportional to H)')
# the parameter scale is about 2^8237 (coefficient bit lengths grow by ~8237 per degree), so small t means t*2^8237 small
for k in (2,4,6):
    t=Fr(1,2**8240*10**k); w=point(t); X=X_of(w); g=12*sum(x*x for x in w[:4])*den**4
    sq=[Fr(12*X[i][j]**2,g) for i in range(n) for j in range(n)]   # n X_c^2/gamma
    Fv=max(abs(x-1) for x in sq); ss=sorted(sq); Dl=min(b-a for a,b in zip(ss,ss[1:]))/12   # Delta = min |X_c^2-X_c'^2|/gamma
    print('t=2^-8240*1e-%d: nonzero entries %s, distinct squares %d/144, F=%.3e, Delta=%.3e, Delta/F=%.6f'%(k,all(X[i][j] for i in range(n) for j in range(n)),len(set(sq)),float(Fv),float(Dl),float(Dl/Fv)),flush=True)
