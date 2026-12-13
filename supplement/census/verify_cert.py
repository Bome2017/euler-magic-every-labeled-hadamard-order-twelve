# Independent re-check of certificates written by ex12flag.c. For each recorded pass we recompute every flag condition
# from the recorded choices (tangent v, child w, basis change R, coefficients a1, a2) over GF(1000003), using the Python
# forms of lib/hadfam.py rather than the C code. Standalone port of the research script A30/verify_cert.py.
# Usage: python3 verify_cert.py cert_file [cert_file ...]
import os, sys
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','lib'))
import numpy as np, hadfam as fl
P=1000003; fl.setp(P); H,sigs=fl.load_inputs()
def check(X,sig,C,v,w,R,a1,a2):
    F,_=fl.forms(X,sig,C); e=fl.E
    assert fl.rank([M@e%P for M in F])==3
    assert all(int(M@e%P@v%P)==0 for M in F)                       # v tangent
    Rm=np.array(R,dtype=np.int64).reshape(3,3); assert fl.detp(Rm%P)
    Fb=[sum(int(Rm[i,j])*F[j] for j in range(3))%P for i in range(3)]
    g=fl.q(Fb[0],v); assert g; gi=pow(g,-1,P)
    H1,H2=[(M-(fl.q(M,v)*gi%P)*Fb[0])%P for M in Fb[1:]]
    assert fl.q(H1,v)==0 and fl.q(H2,v)==0
    R4=[H1@e%P,H2@e%P,H1@v%P,H2@v%P]; assert fl.rank(R4)==4
    assert all(int(r@w%P)==0 for r in R4)                           # w in kernel of the four rows
    assert fl.b(Fb[0],e,w)
    h1,h2=fl.q(H1,w),fl.q(H2,w); assert (h1,h2)!=(0,0)
    G1=(a1*H1+a2*H2)%P; assert fl.q(G1,w); J=(h2*H1-h1*H2)%P; assert fl.q(J,w)==0
    T2=[H1@e%P,H2@e%P,J@v%P,J@w%P]; assert fl.rank(T2)==4 and fl.rank(T2+[G1@v%P])==5
    return True
n=0
for fname in sys.argv[1:]:
    lines=open(fname).read().split('\n')
    for li,line in enumerate(lines):
        if not line.strip(): continue
        parts=[p.split() for p in line.split('|')]
        if len(parts)<6 or len(parts[-1])<3:
            assert li>=len(lines)-2, 'malformed line inside file'; print('skipped truncated final line of',fname); continue
        if parts[1][0]=='pi':   # fallback file: Pi | pi .. | s .. | v | w | R | a
            Pm=list(map(int,parts[0])); pi=list(map(int,parts[1][1:])); sg=list(map(int,parts[2][1:])); off=3
            si=int(os.path.basename(fname).split('_s')[1].split('_')[0])
        else:
            si=int(parts[0][0]); Pm=list(map(int,parts[1])); pi=list(range(12)); sg=[1]*12; off=2
        C=np.zeros((12,12),dtype=np.int64)
        for i in range(12): C[pi[i],i]=sg[i]%P
        v=np.array(list(map(int,parts[off][1:])),dtype=np.int64); w=np.array(list(map(int,parts[off+1][1:])),dtype=np.int64)
        R=list(map(int,parts[off+2][1:])); a1,a2=map(int,parts[off+3][1:])
        X=[[H[i][Pm[j]] for j in range(12)] for i in range(12)]
        assert check(X,sigs[si],C,v,w,R,a1,a2); n+=1
print('certificates re-verified',n)
