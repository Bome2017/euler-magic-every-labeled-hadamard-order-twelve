# Proposition 33.4 (block criterion at a signed-permutation frame). Forms are block diagonal: K = Kq (+) Ku.
#   F2: I4, W_D, W_A linearly independent (q-blocks of F0, FD, FA independent)
#   F3: no nonzero member of the u-net <I8, Z_D, Z_A> has rank <= 6  (modular Macaulay certificate on 7x7 minors)
#   F3w: the rank<=6 locus of the u-net is finite (line test), to be combined with "no compression"
import sys,random,numpy as np
sys.path.insert(0,'/home/user/tc/A31'); sys.path.insert(0,'/home/user/tc/A32')
import cert, cert2
fl=cert2.fl; P=cert2.P
def blockdiag(F): return all(not np.any(M[:4,4:]%P) for M in F)
def F2(F): return fl.rank([fl.sym_vec(M[:4,:4]%P) for M in F])==3
def unet_rank_le6_empty(F,ngen=4,Nmax=24):
    U=[M[4:,4:]%P for M in F]
    if fl.rank([fl.sym_vec(M) for M in U])<3: return False          # some member has Ku = 0
    K=lambda a,b,c:(a*U[0]+b*U[1]+c*U[2])%P; gens=[]
    for _ in range(ngen):
        A=cert.randmat(7,8); B=cert.randmat(8,7)
        gens.append((7,cert.interp(lambda a,b,c,A=A,B=B: fl.pc.detp(A@K(a,b,c)%P@B%P),7)))
    return cert.macaulay_empty(gens,Nmax) is not None
def unet_rank_le6_finite(F,tries=3):
    U=[M[4:,4:]%P for M in F]
    if fl.rank([fl.sym_vec(M) for M in U])<3: return False
    for _ in range(tries):
        K1=sum(random.randrange(P)*M for M in U)%P; K2=sum(random.randrange(P)*M for M in U)%P
        xs=list(range(1,9)); g=None
        for _ in range(4):
            A=cert.randmat(7,8); B=cert.randmat(8,7)
            c=cert2.interp1([fl.pc.detp(A@((K1+t*K2)%P)%P@B%P) for t in xs],xs); g=c if g is None else cert2.pgcd(g,c)
        if len(cert2.ptrim(g))<=1 and fl.rank(K2)>6: return True
    return False
def blockcheck(F):
    assert blockdiag(F)
    g3=fl.rank(cert2.gradients(F))==3
    out=dict(g3=g3,F2=F2(F),F3=unet_rank_le6_empty(F))
    if not out['F3']: out['F3w']=unet_rank_le6_finite(F); out['comp']=cert2.comp(F) if g3 else None
    out['prop'] = g3 and out['F2'] and (out['F3'] or (out['F3w'] and not out['comp']))
    return out
