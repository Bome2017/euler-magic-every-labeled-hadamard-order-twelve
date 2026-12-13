# Phase 6ad. Theorem A (noncompression => conditions (1),(2) of Criterion 32.3 at generic roots) and Theorem B
# (independent gradients + noncompression + finite joint locus B => successful rational roots), where
#   B = { [K] in P(N) : rank K <= 8  and  rank Kbar <= 4 },  Kbar = K restricted to T, modulo the radical vector P.
# Exact certificate that B is finite (guarded, per Codex audit ccf8fc9): one projective line K1 + t K2 with
#   * independent endpoints (coefficient vectors c1, c2 independent mod p, hence over Q),
#   * projected 9x9 determinants det(A K(t) B) (degree <= 9) and projected 5x5 determinants of the 9x9 restricted
#     matrix Tb^T K(t) Tb (degree <= 5), each interpolated exactly, zero polynomials skipped,
#   * the joint gcd is a NONZERO constant (trimmed length exactly 1; an all-zero family never certifies),
#   * the point at infinity K2 is outside B (rank K2 > 8 or rank Kbar2 > 4).
# Then B misses the line over Qbar (Codex lifting rule 4), so B is finite (every plane curve meets every line).
import sys,random,numpy as np
sys.path.insert(0,'/home/user/tc/A33'); sys.path.insert(0,'/home/user/tc/A32'); sys.path.insert(0,'/home/user/tc/A31')
import thm34 as t34
c2=t34.c2; fl=c2.fl; P=c2.P
def restricted(F,Tb=None):
    Tb=c2.tangent_basis(F) if Tb is None else Tb
    return [Tb.T@M%P@Tb%P for M in F]
def _line_polys(mat_of_t,size,k,deg,nproj):
    """projected k x k determinants of mat_of_t(t) (size x size), interpolated on deg+1 points"""
    xs=list(range(1,deg+2)); out=[]
    for _ in range(nproj):
        A=c2.randmat(k,size); Bm=c2.randmat(size,k)
        out.append(c2.interp1([fl.pc.detp(A@mat_of_t(x)%P@Bm%P) for x in xs],xs))
    return out
def strict_gcd(polys):
    """gcd of the nonzero polynomials; returns (certified_no_affine_root, number_of_nonzero_polys)"""
    g=None; nz=0
    for f in polys:
        f=c2.ptrim(f)
        if not f: continue          # identically zero projection: ignore, never certifies
        nz+=1; g=f if g is None else c2.pgcd(g,f)
        if len(g)==1: return True,nz
    return (g is not None and len(c2.ptrim(g))==1),nz
def B_line_empty(F,R,nproj=4):
    while True:
        cA=[random.randrange(P) for _ in range(3)]; cB=[random.randrange(P) for _ in range(3)]
        if fl.rank([cA,cB])==2: break
    K1=sum(cA[i]*F[i] for i in range(3))%P; K2=sum(cB[i]*F[i] for i in range(3))%P
    R1=sum(cA[i]*R[i] for i in range(3))%P; R2=sum(cB[i]*R[i] for i in range(3))%P
    pf=_line_polys(lambda t:(K1+t*K2)%P,12,9,9,nproj)
    pr=_line_polys(lambda t:(R1+t*R2)%P,9,5,5,nproj)
    ok,nz=strict_gcd(pf+pr)
    inf_out=fl.rank(K2)>8 or fl.rank(R2)>4
    return ok and inf_out
def Bfin(F,R=None,tries=3):
    R=restricted(F) if R is None else R
    return any(B_line_empty(F,R) for _ in range(tries))
def X8_line_empty_strict(F,nproj=4):
    while True:
        cA=[random.randrange(P) for _ in range(3)]; cB=[random.randrange(P) for _ in range(3)]
        if fl.rank([cA,cB])==2: break
    K1=sum(cA[i]*F[i] for i in range(3))%P; K2=sum(cB[i]*F[i] for i in range(3))%P
    ok,_=strict_gcd(_line_polys(lambda t:(K1+t*K2)%P,12,9,9,nproj))
    return ok and fl.rank(K2)>8
def X8fin(F,tries=3): return any(X8_line_empty_strict(F) for _ in range(tries))
def thmB(F):
    g3=fl.rank(c2.gradients(F))==3
    if not g3: return dict(g3=False,applies=False)
    R=restricted(F); comp=fl.rank([fl.sym_vec(x) for x in R])<3
    o=dict(g3=True,comp=comp,Bfin=Bfin(F,R),X8fin=X8fin(F))
    o['applies']=(not comp) and o['Bfin']
    return o
def thmA_root(F):
    """conditions (1) and (2) at one random root: rank of [N_P ; H1_v ; H2_v] = 5 (pivot-free form)"""
    v,Rm=fl.rand_root(F); st=fl.crit3(F,v,Rm)
    return st not in ('rankT1','G_P|S=0','G(v)'), st
