# Exact checks of two candidate counterexamples to Conjecture 34.6 for general real symmetric pairs (A, B), 8 x 8.
#  (R) realified complex Hermitian 4x4 pair: X + iY -> [[X, -Y], [Y, X]]; every member has every eigenvalue doubled.
#  (S) singular congruence pencil: two copies of the 3x3 block with kernel (0, t, -1) plus a 2x2 block, conjugated by
#      a random integer congruence S^T (.) S; 0 is an eigenvalue of multiplicity >= 2 of every member.
# Certificates mod p: commutant dimension (mod-p dim >= rational dim; it is >= 1, resp. >= 2 for (R)), and the
# simple-spectrum certificate fails at every sampled (b, c) (the exact reason Delta == 0 is the structural argument).
import sys,random,json; sys.path.insert(0,'/home/user/tc/A33'); import thm34 as t34, numpy as np
random.seed(17); fl=t34.fl; fl.setp(t34.P); P=t34.P; I8=np.eye(8,dtype=np.int64)
def comm_dim(A,B):
    E=lambda M:(np.kron(I8,M.T)-np.kron(M,I8))%P
    return len(fl.kernel(np.vstack([E(A),E(B)])))
def gen_alg_dim(A,B,depth=6):   # dimension of the unital algebra generated (words up to given length), mod p
    W=[I8]; cur=[I8]
    for _ in range(depth):
        cur=[(w@X)%P for w in cur for X in (A,B)]; W+=cur
        if fl.rank([w.ravel() for w in W])==64: break
    return fl.rank([w.ravel() for w in W])
def ss_any(A,B,tries=20):
    for _ in range(tries):
        b,c=random.randrange(1,P),random.randrange(1,P); f=t34.charpoly((b*A+c*B)%P)
        if len(t34.c2.ptrim(t34.c2.pgcd(f,t34.deriv(f))))<=1: return True
    return False
def rsym(k,lo=-5,hi=5):
    M=np.array([[random.randint(lo,hi) for _ in range(k)] for _ in range(k)],dtype=np.int64); return M+M.T
def rskew(k): M=np.array([[random.randint(-5,5) for _ in range(k)] for _ in range(k)],dtype=np.int64); return M-M.T
def realify(X,Y): return np.block([[X,-Y],[Y,X]])
out={}
A=realify(rsym(4),rskew(4)); B=realify(rsym(4),rskew(4))
assert not np.any(A-A.T) and not np.any(B-B.T)
out['R']=dict(commutant_dim=comm_dim(A%P,B%P),algebra_dim=gen_alg_dim(A%P,B%P),simple_spectrum_member_found=ss_any(A%P,B%P))
A1=np.array([[0,1,0],[1,0,0],[0,0,0]]); B1=np.array([[0,0,1],[0,0,0],[1,0,0]])
A0=np.zeros((8,8),dtype=np.int64); B0=A0.copy()
A0[:3,:3]=A1; A0[3:6,3:6]=A1; B0[:3,:3]=B1; B0[3:6,3:6]=B1; A0[6:,6:]=rsym(2); B0[6:,6:]=rsym(2)
S=np.array([[random.randint(-3,3) for _ in range(8)] for _ in range(8)],dtype=np.int64)
while fl.pc.detp(S%P)==0: S=np.array([[random.randint(-3,3) for _ in range(8)] for _ in range(8)],dtype=np.int64)
A=S.T@A0@S; B=S.T@B0@S
out['S']=dict(commutant_dim=comm_dim(A%P,B%P),algebra_dim=gen_alg_dim(A%P,B%P),simple_spectrum_member_found=ss_any(A%P,B%P),
   corank_at_random_member=8-fl.rank((random.randrange(P)*A+random.randrange(P)*B)%P))
print(json.dumps(out))
