# negative controls: the tester must fail where a successful flag is impossible or the input is degenerate
import sys,json,random,numpy as np
sys.path.insert(0,'.'); import flag as fl
random.seed(11); fl.setp(101); P=101
out={}
# (a) sigma = identity: FA = FD, gradient rank 2
H=fl.pc.paley1(11); n=12
C=fl.rand_orth(n); F,_=fl.forms(H,list(range(n)),C); out['sigma=identity']=fl.flag_test(F)[0:3:2]
# (b) three quadrics supported on 4 of 12 coordinates with a common zero e (independent gradients there):
#     any tangent w in the kernel of the four rows vanishes on the support, so B_G0(P,w)=0 always
e=fl.E
def supp_form():
    while True:
        A=np.zeros((12,12),dtype=np.int64); idx=[0,1,2,4]
        S_=np.array([[random.randrange(P) for _ in range(4)] for _ in range(4)]); S_=(S_+S_.T)%P
        for a,i in enumerate(idx):
            for c,j in enumerate(idx): A[i,j]=S_[a,c]
        # force A(e)=0 by adjusting the (4,4) entry: e has entries at 0 and 4
        A[4,4]=(-A[0,0]-2*A[0,4])%P
        return A
Fs=[supp_form() for _ in range(3)]
print('support-4 gradient rank',fl.rank([M@e%P for M in Fs]))
out['support-4 system']=fl.flag_test(Fs,tries=50)[0:3:2]
# (c) n = 4 (no octonion block): the u-variables enter only M0
H4=[[1,1,1,1],[1,-1,1,-1],[1,1,-1,-1],[1,-1,-1,1]]; s4=[1,0,3,2]
C=fl.rand_orth(4); 
def forms4(H,sig,C):
    n=4; Hm=np.array(H)%P; gens=[(C@np.pad(fl.pc.L4[b],((0,0),(0,0)))%P@C.T%P@Hm%P) if b<4 else np.zeros((4,4),dtype=np.int64) for b in range(12)]
    Dm=np.array([[g[i,i] for g in gens] for i in range(n)]); Am=np.array([[g[i,sig[i]] for g in gens] for i in range(n)])
    Eq=np.diag([1]*4+[0]*8).astype(np.int64); M0=np.diag([1]*4+[-1]*8).astype(np.int64)%P
    return [M0,(Dm.T@Dm-n*Eq)%P,(Am.T@Am-n*Eq)%P]
out['n=4 (no octonion block)']=fl.flag_test(forms4(H4,s4,C),tries=50)[0:3:2]
for k,v in out.items(): print(k, 'pass' if v[0] else 'fail', 'stages', sorted(set(v[1])))
