# Theorem 33.2 certificate (exact via reduction mod p) and helpers.
#   g3   : the three gradients at P are independent
#   comp : some nonzero member vanishes on T (compression)  <=> the restrictions F_i|T are linearly dependent
#   x8fin: the rank<=8 locus X8 of P(N) is finite, certified by X8 n L = empty for one line L (any curve meets L)
# Theorem 33.2: g3 and x8fin  =>  (frame admits a successful rational root  <=>  not comp).
import sys,random,numpy as np
sys.path.insert(0,'/home/user/tc/A30/flag'); import flag as fl
P=1000003
def setp(): fl.setp(P)
def pmod(a): return [x%P for x in a]
def ptrim(a):
    a=pmod(a)
    while a and a[-1]==0: a.pop()
    return a
def pdivmod(a,b):
    a=ptrim(a); b=ptrim(b); inv=pow(b[-1],-1,P); q=[0]*max(1,len(a)-len(b)+1)
    while len(a)>=len(b) and a:
        c=a[-1]*inv%P; d=len(a)-len(b); q[d]=c
        for i,x in enumerate(b): a[i+d]=(a[i+d]-c*x)%P
        a=ptrim(a)
    return q,a
def pgcd(a,b):
    a,b=ptrim(a),ptrim(b)
    while b: a,b=b,pdivmod(a,b)[1]
    return a
def interp1(vals,xs):
    # Lagrange interpolation mod P, returns coefficient list
    n=len(xs); coef=[0]*n
    for i in range(n):
        num=[1]; den=1
        for j in range(n):
            if j==i: continue
            num=[(-xs[j]*num[0])%P]+[(num[k-1]-xs[j]*num[k])%P for k in range(1,len(num))]+[num[-1]]
            den=den*(xs[i]-xs[j])%P
        c=vals[i]*pow(den,-1,P)%P
        for k in range(n): coef[k]=(coef[k]+c*num[k])%P
    return coef
def randmat(r,c): return np.array([[random.randrange(P) for _ in range(c)] for _ in range(r)],dtype=np.int64)
def gradients(F): return [M@fl.E%P for M in F]
def tangent_basis(F): return np.array(fl.kernel(gradients(F)),dtype=np.int64).T   # 12 x 9
def comp(F):
    Tb=tangent_basis(F); R=[fl.sym_vec(Tb.T@M%P@Tb%P) for M in F]
    return fl.rank(R)<3
def x8_on_line_empty(F,ngen=4):
    K1=sum(random.randrange(P)*M for M in F)%P; K2=sum(random.randrange(P)*M for M in F)%P
    xs=list(range(1,11)); g=None
    for _ in range(ngen):
        A=randmat(9,12); B=randmat(12,9)
        vals=[fl.pc.detp(A@((K1+t*K2)%P)%P@B%P) for t in xs]
        c=interp1(vals,xs); g=c if g is None else pgcd(g,c)
        if len(ptrim(g))<=1: break
    finite_part_empty=len(ptrim(g))<=1           # no common affine root t
    return finite_part_empty and fl.rank(K2)>8     # and the point at infinity (K2) has rank >= 9
def x8fin(F,tries=3):
    return any(x8_on_line_empty(F) for _ in range(tries))
def certify2(F):
    g=fl.rank(gradients(F))
    if g<3: return dict(g3=False)
    return dict(g3=True,comp=comp(F),x8fin=x8fin(F))
def direct(F,roots=20):
    """count successful roots of Criterion 32.3 among random tangent roots"""
    ok=0
    for _ in range(roots):
        v,R=fl.rand_root(F)
        if fl.crit3(F,v,R)=='ok': ok+=1
    return ok
