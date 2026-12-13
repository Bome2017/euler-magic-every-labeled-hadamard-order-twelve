# Phase 6z check of the seven-generator deduction for the mixed quaternion-octonion family (order 8k+4).
# (1) published 15-row matching certificate rebuilt inside the octonion block of an order-12 mixed frame: det = -2;
# (2) quaternion-coordinate reflection R: U_b(CR)=U_b(C) for the seven octonion imaginary generators, det(CR)=-det C;
# (3) for the five control labelings and rational conjugators in BOTH determinant components (independent random
#     products of rational reflections, not CR): restricted gradients rank 2 on the seven octonion directions, and for every
#     cell pair the 3x7 matrix [<U_b,F_D>;<U_b,F_A>;<U_b,phi_c-phi_c'>] has rank 3 (exact integer Gram determinants);
# (4) full no-forced-comparison in so(n) at each control (exact).
import json, random, sys, itertools
from fractions import Fraction as Fr
from math import lcm
random.seed(int(sys.argv[1]) if len(sys.argv)>1 else 6)
cert=json.load(open('/home/user/tc/A29/src/Math_Transfer_Certificates/mixed_certificates.json'))
def conj(x): return [x[0]]+[-t for t in x[1:]]
def mul(x,y):
    if len(x)==1: return [x[0]*y[0]]
    h=len(x)//2; a,b,c,d=x[:h],x[h:],y[:h],y[h:]
    return [s-t for s,t in zip(mul(a,c),mul(conj(d),b))]+[s+t for s,t in zip(mul(d,a),mul(b,conj(c)))]
def Lmats(m):
    E=[[1 if i==j else 0 for i in range(m)] for j in range(m)]
    return [[[mul(E[b],E[j])[i] for j in range(m)] for i in range(m)] for b in range(m)]
L4,L8=Lmats(4),Lmats(8)
def mm(A,B):
    Bt=list(zip(*B)); return [[sum(a*b for a,b in zip(r,c)) for c in Bt] for r in A]
def T(A): return [list(r) for r in zip(*A)]
def eye(n): return [[Fr(int(i==j)) for j in range(n)] for i in range(n)]
def refl(v):
    n=len(v); nv=sum(x*x for x in v); return [[Fr(int(i==j))-Fr(2*v[i]*v[j],nv) for j in range(n)] for i in range(n)]
def rand_C(n,odd):
    C=eye(n); k=0
    while True:
        k+=1; C=mm(C,refl([random.randint(-3,3) or 1 for _ in range(n)]))
        if k>=n and k%2==(1 if odd else 0): return C
def det_sign_parity(C):
    # exact determinant via fraction Gaussian elimination
    A=[r[:] for r in C]; n=len(A); d=Fr(1)
    for k in range(n):
        p=next(i for i in range(k,n) if A[i][k]!=0)
        if p!=k: A[k],A[p]=A[p],A[k]; d=-d
        d*=A[k][k]
        for i in range(k+1,n):
            f=A[i][k]/A[k][k]
            if f: A[i]=[x-f*y for x,y in zip(A[i],A[k])]
    return d
def oct_gens(C,n):
    out=[]
    for b in range(1,8):
        B=[[0]*n for _ in range(n)]
        for s in range(4,n,8):
            for i in range(8):
                for j in range(8): B[s+i][s+j]=L8[b][i][j]
        out.append(mm(mm(C,B),T(C)))
    return out
# ---------- (1) the published matching certificate inside the octonion block -------------
# paper's octonion table: e_i e_j = e_h on cyclic permutations of these triples
tri=[(1,2,3),(1,4,5),(1,7,6),(2,4,6),(2,5,7),(3,4,7),(3,6,5)]
prod={}
for (i,j,h) in tri:
    for (x,y,z) in ((i,j,h),(j,h,i),(h,i,j)): prod[(x,y)]=(z,1); prod[(y,x)]=(z,-1)
def pmul(i,j):  # e_i e_j -> (index, sign)
    if i==0: return (j,1)
    if j==0: return (i,1)
    if i==j: return (0,-1)
    return prod[(i,j)]
PL=[]
for b in range(7):
    M=[[0]*8 for _ in range(8)]
    for j in range(8):
        h,s=pmul(b+1,j); M[h][j]=s
    PL.append(M)
for b in range(7):
    for c in range(7):
        S=[[x+y for x,y in zip(r1,r2)] for r1,r2 in zip(mm(PL[b],PL[c]),mm(PL[c],PL[b]))]
        assert S==[[-2*(b==c)*(i==j) for j in range(8)] for i in range(8)]
    assert T(PL[b])==[[-x for x in r] for r in PL[b]]
frames={1:("01234567",{6,7}),2:("01234567",{5,7}),16:("01234657",{7}),24:("01234675",set()),48:("01243567",{7}),64:("01243657",set()),72:("01243675",{6})}
match_str="01 23 45|01 24 35|01 25 34|02 13 45|02 14 35|02 15 34|03 12 45|03 14 25|03 15 24|04 12 35|04 13 25|04 15 23|05 12 34|05 13 24|05 14 23"
matchings=[[(int(e[0]),int(e[1])) for e in m.split()] for m in match_str.split('|')]
rows=[(0,64,"045"),(1,16,"045"),(2,16,"036"),(3,48,"145"),(4,1,"145"),(5,1,"136"),(6,48,"235"),(7,1,"246"),(8,2,"235"),(9,16,"234"),(10,24,"134"),(11,24,"035"),(12,48,"136"),(13,64,"036"),(14,72,"035")]
n=12; off=4    # octonion block occupies coordinates 4..11 of the order-12 mixed frame; quaternion block 0..3 left identity
def det3(M): return (M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1])-M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0])+M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0]))
Crows=[]
for r,f,t in rows:
    pi,neg=frames[f]; d=[-1 if i in neg else 1 for i in range(8)]
    Cf=[[0]*8 for _ in range(8)]
    for i in range(8): Cf[int(pi[i])][i]=d[i]
    Cfull=[[int(i==j) for j in range(n)] for i in range(n)]
    for i in range(8):
        for j in range(8): Cfull[off+i][off+j]=Cf[i][j]
    U=[]
    for b in range(7):
        B=[[0]*n for _ in range(n)]
        for i in range(8):
            for j in range(8): B[off+i][off+j]=PL[b][i][j]
        Ub=mm(mm(Cfull,B),T(Cfull)); s=-d[b+1]
        U.append([[s*x for x in row] for row in Ub])
    assert all(U[b][i][j]==0 for b in range(7) for i in range(4) for j in range(n))   # zero on the quaternion block
    tt=[int(c) for c in t]
    Crows.append([det3([[U[tt[rr]][off+e[0]][off+e[1]] for e in m] for rr in range(3)]) for m in matchings])
def ex(lst): 
    v=[0]*15
    for s,k in lst: v[k]+=s
    return v
table=[ex([(-1,0),(-1,13)]),ex([(-1,1),(-1,14)]),ex([(1,2),(1,11)]),ex([(-1,3),(1,14)]),ex([(1,4),(-1,13)]),ex([(1,5),(-1,10)]),ex([(1,6),(-1,11)]),ex([(-1,7),(1,12)]),
       ex([(1,8),(-1,9)]),ex([(1,7),(-1,9)]),ex([(1,4),(-1,10)]),ex([(1,1),(1,11)]),ex([(-1,5),(-1,7)]),ex([(1,2),(-1,8)]),ex([(-1,0),(-1,8)])]
def idet(M):
    A=[[Fr(x) for x in r] for r in M]; return det_sign_parity(A)
res={'matching_rows_match_published_table':Crows==table,'matching_det':int(idet(Crows))}
print('matching certificate inside octonion block of order-12 mixed frame:',res,flush=True)
# ---------- (2)-(4) per control ----------
def gram_rank(vecs):
    # exact rank of up to 3 integer/rational vectors through Gram determinants
    G=[[sum(a*b for a,b in zip(u,v)) for v in vecs] for u in vecs]
    if len(vecs)==2: return 2 if G[0][0]*G[1][1]-G[0][1]**2!=0 else (1 if any(G[i][i] for i in range(2)) else 0)
    return 3 if det3(G)!=0 else -1
out=[]
for rec in cert:
    H=rec['H']; sig=rec['sigma']; n=len(H); tag=rec['tag']
    MD=[[H[i][j]*H[j][j] for j in range(n)] for i in range(n)]; MA=[[H[i][sig[j]]*H[j][sig[j]] for j in range(n)] for i in range(n)]
    FD=[[MD[j][i]-MD[i][j] for j in range(n)] for i in range(n)]; FA=[[MA[j][i]-MA[i][j] for j in range(n)] for i in range(n)]
    E=[(i,j) for i in range(n) for j in range(i+1,n)]
    fD=[FD[i][j] for i,j in E]; fA=[FA[i][j] for i,j in E]
    regular=gram_rank([fD,fA])==2
    # phi_{au}(K)=H_au (KH)_au : coefficient on edge (i,j), i<j: K_ij appears in (KH)_{iu} with H_ju, in (KH)_{ju} with -H_iu
    def phi(a,u):
        v=[0]*len(E)
        for k,(i,j) in enumerate(E):
            if i==a: v[k]+=H[a][u]*H[j][u]
            if j==a: v[k]-=H[a][u]*H[i][u]
        return v
    PH={(a,u):phi(a,u) for a in range(n) for u in range(n)}
    cells=list(PH)
    forced=0; pairs=0
    for c1,c2 in itertools.combinations(cells,2):
        pairs+=1; d=[x-y for x,y in zip(PH[c1],PH[c2])]
        if gram_rank([fD,fA,d])!=3: forced+=1
    comp=[]
    for odd in (False,True):
        for trial in range(2):
            C=rand_C(n,odd); dt=det_sign_parity(C); assert dt==(-1 if odd else 1)
            U=oct_gens(C,n)
            lD=[sum(U[b][i][j]*FD[i][j] for i,j in E) for b in range(7)]
            lA=[sum(U[b][i][j]*FA[i][j] for i,j in E) for b in range(7)]
            r2=gram_rank([lD,lA])
            # reflection check: R on quaternion coordinate 0
            R=eye(n); R[0][0]=Fr(-1)
            U2=oct_gens(mm(C,R),n); refl_ok=(U2==U) and det_sign_parity(mm(C,R))==-dt
            # edge-coefficient matrix of the seven generators, then each comparison's restriction
            Ue=[[U[b][i][j] for i,j in E] for b in range(7)]
            bad=0
            for c1,c2 in itertools.combinations(cells,2):
                d=[x-y for x,y in zip(PH[c1],PH[c2])]
                lB=[sum(a*b for a,b in zip(Ue[b],d)) for b in range(7)]
                if gram_rank([lD,lA,lB])!=3: bad+=1
            comp.append(dict(det=int(dt),trial=trial,restricted_gradient_rank=r2,reflection_commutes_and_flips_det=refl_ok,unseparated_pairs_on_7_octonion_dirs=bad))
            print(tag,comp[-1],flush=True)
    res=dict(tag=tag,n=n,regular=regular,cell_pairs=pairs,forced_comparisons_in_so_n=forced,components=comp)
    print(json.dumps(res),flush=True); out.append(res)
json.dump(dict(matching=res if False else None,controls=out),open('deduce_result.json','w'),indent=1)
