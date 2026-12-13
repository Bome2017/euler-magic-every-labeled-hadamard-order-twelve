# Phase 6ae. Theorem C: independent gradients + noncompression + finite restricted rank<=2 locus
#   R2 = { [K] in P(N) : rank Kbar <= 2 }  (Kbar = K on T modulo the radical vector P)
# give successful rational roots. Guarded modular certificate that R2 is finite (same guards as thmB.Bfin):
#   independent endpoints; projected 3x3 determinants of the 9x9 restricted matrix (degree <= 3, 4 interpolation
#   points), zero polynomials skipped; gcd of the nonzero ones a NONZERO constant; point at infinity rank Kbar2 > 2.
# A positive certificate mod p lifts (Codex rule 4): R2 misses a line over Qbar, hence R2 is finite.
# Dichotomy (note 36): R2 is either finite or a whole projective line, so a line test is also a classification test.
import sys,random; sys.path.insert(0,'/home/user/tc/A34'); import thmB as tb
c2=tb.c2; fl=tb.fl; P=tb.P
def R2_line_empty(R,nproj=4):
    while True:
        cA=[random.randrange(P) for _ in range(3)]; cB=[random.randrange(P) for _ in range(3)]
        if fl.rank([cA,cB])==2: break
    R1=sum(cA[i]*R[i] for i in range(3))%P; R2=sum(cB[i]*R[i] for i in range(3))%P
    ok,nz=tb.strict_gcd(tb._line_polys(lambda t:(R1+t*R2)%P,9,3,3,nproj))
    return ok and fl.rank(R2)>2
def R2fin(R,tries=3): return any(R2_line_empty(R) for _ in range(tries))
def thmC(F):
    g3=fl.rank(c2.gradients(F))==3
    if not g3: return dict(g3=False,applies=False)
    R=tb.restricted(F); comp=fl.rank([fl.sym_vec(x) for x in R])<3
    r2=R2fin(R); return dict(g3=True,comp=comp,R2fin=r2,applies=(not comp) and r2)
