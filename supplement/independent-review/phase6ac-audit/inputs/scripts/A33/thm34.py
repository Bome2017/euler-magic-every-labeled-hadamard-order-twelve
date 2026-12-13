# Theorem 34.1 checker at signed-permutation (aligned) frames, and the simple-spectrum certificate (Lemma 34.3).
#   g3    : the three gradients at P are independent (F1)
#   comp  : compression (some nonzero member vanishes on T)
#   ss    : some member b Z_D + c Z_A of the octonion pencil has 8 distinct eigenvalues; certified exactly by
#           gcd(f, f') = 1 mod p for the characteristic polynomial f of an integer member (disc f != 0 mod p => != 0)
#   r6fin : the rank<=6 locus R6_u of the octonion net is finite (line test, as in note 33)
#   F3    : R6_u empty (Macaulay certificate, note 33)
# Theorem 34.1: g3 and not comp and R6_u finite  =>  successful rational roots.  Lemma 34.3: ss <=> R6_u finite.
import sys,random,numpy as np
sys.path.insert(0,'/home/user/tc/A32'); sys.path.insert(0,'/home/user/tc/A31')
import blockcrit as bc
c2=bc.cert2; fl=c2.fl; P=c2.P
def charpoly(M):
    xs=list(range(1,10)); I=np.eye(M.shape[0],dtype=np.int64)
    return c2.interp1([fl.pc.detp((x*I-M)%P) for x in xs],xs)
def deriv(f): return [(i*f[i])%P for i in range(1,len(f))]
def ss_cert(F,tries=3):
    U=[M[4:,4:] for M in F]
    for _ in range(tries):
        b,c=random.randrange(1,P),random.randrange(1,P)
        M=(b*U[1]+c*U[2])%P; f=charpoly(M)
        if len(c2.ptrim(c2.pgcd(f,deriv(f))))<=1: return True
    return False
def thm34(F):
    assert bc.blockdiag(F)
    g3=fl.rank(c2.gradients(F))==3
    o=dict(g3=g3)
    if not g3: o['applies']=False; return o
    o['comp']=c2.comp(F); o['ss']=ss_cert(F); o['r6fin']=bc.unet_rank_le6_finite(F); o['F2']=bc.F2(F)
    o['applies']=(not o['comp']) and (o['ss'] or o['r6fin'])
    return o
