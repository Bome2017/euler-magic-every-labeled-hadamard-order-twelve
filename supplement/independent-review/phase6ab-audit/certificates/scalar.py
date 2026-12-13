"""Exact block rank and containment tests on the five fixed order-12 scalar records.
No frame selection. Direct cofactors of a ternary matrix of linear forms."""
from pathlib import Path
from collections import defaultdict
import sys, json, hashlib, itertools
import sympy as S
if not __debug__: raise SystemExit('enable assertions')
here=Path(__file__).resolve().parent
p=1000003
def read():
    src=(here/'scalar_inputs.json').read_bytes()
    assert hashlib.sha256(src).hexdigest()=='d367eec2ff74894c956846157c1db41c66577b19837bcb82d02756e75c28d62c'
    return json.loads(src)
def make(n):
    L=[S.eye(n)]+[S.zeros(n) for i in range(n-1)]
    for a in range(1,n):L[a][a,0]=1;L[a][0,a]=-1
    for line in ('123','145','176','246','257','347','365'):
        if max(map(int,line))>=n:continue
        for j in range(3):
            a,b,c=map(int,line[j:]+line[:j])
            L[a][c,b]=1;L[b][c,a]=-1
    for a in range(n):
        for b in range(n):
            M=L[a]*L[b].T
            assert M+M.T==2*(a==b)*S.eye(n)
    return L
L4,L8=make(4),make(8)
G=S.diag(S.eye(4),-S.eye(8))
P=S.eye(12)[:,0]+S.eye(12)[:,4]
def forms(H,sig,C):
    n=12
    assert H*H.T==n*S.eye(n) and set(H)=={-1,1}
    assert C*C.T==S.eye(n) and set(C)<={-1,0,1}
    assert sorted(sig)==list(range(n)) and all(sig[i]!=i and sig[sig[i]]==i for i in range(n))
    mat=[C*S.diag(U,S.zeros(8))*C.T*H for U in L4]+[C*S.diag(S.zeros(4),U)*C.T*H for U in L8]
    assert mat[0]+mat[4]==H
    def mark(t):
        R=S.Matrix(n,n,lambda i,b:mat[b][i,t[i]])
        A=R.T*R-n*S.diag(S.eye(4),S.zeros(8))
        assert A[:4,4:]==S.zeros(4,8) and (P.T*A*P)[0]==0
        return A
    return [G,mark(range(n)),mark(sig)]
# Row exterior products. A polynomial of degree l is indexed by the powers of
# b,c. The hidden exponent of a is l-b-c. No interpolation or division.
def minors(U):
    mats=[M.tolist() for M in U]
    mons=[(b,c) for b in range(8) for c in range(8-b)]
    answer=[]
    for skip in range(8):
        prev={0:{(0,0):1}}
        for i in range(8):
            if i==skip:continue
            steps=[[(int(X[i][j]),a,b) for X,(a,b) in zip(mats,[(0,0),(1,0),(0,1)]) if X[i][j]] for j in range(8)]
            nxt=defaultdict(lambda:defaultdict(int))
            for mask,f in prev.items():
                for j in range(8):
                    if mask&(1<<j):continue
                    s=(-1)**((mask>>(j+1)).bit_count())
                    out=nxt[mask|(1<<j)]
                    for d,a,b in steps[j]:
                        for (r,t),v in f.items():out[r+a,t+b]+=s*d*v
            prev=nxt
        for j in range(skip+1):
            h=prev[255^(1<<j)]
            answer.append([h[m] for m in mons])
            for a,b,c in [(3,-1,1),(0,2,1)]:
                assert sum(h[r,t]*a**(7-r-t)*b**r*c**t for r,t in mons)==(U[0]*a+U[1]*b+U[2]*c).minor_submatrix(skip,j).det()
    return S.Matrix(answer)
def run():
    t=S.Symbol('t')
    for i,row in enumerate(read()):
        F=forms(S.Matrix(row['H']),row['sig'],S.Matrix(row['C']))
        B=S.Matrix.hstack(*(M*P for M in F))
        assert B.rank()==3
        T=S.Matrix.hstack(*B.T.nullspace())
        assert T.cols==9 and B.T*T==S.zeros(3,9)
        D,A=[M+8*G for M in F[1:]]
        assert all(M[:4,:]==S.zeros(4,12) for M in (D,A))
        X,Y=D[4:,4:],A[4:,4:]
        R=[T.T*M*T for M in [D,A]]
        assert [M.rank() for M in R]==[5,5] and S.Matrix.hstack(*(M.reshape(81,1) for M in R)).rank()==2
        # F3 using all 36 upper triangular cofactor polynomials.
        U=[-S.eye(8),X,Y]
        assert S.Matrix.hstack(*(M.reshape(64,1) for M in U)).rank()==3
        C=minors(U)
        assert C.shape==(36,36)
        z=int(C.det(method='domain-ge'))%p
        print('fixture',i,'G3 and L0 restrictions 5 5 independent, cofactor determinant mod p',z)
        assert z==[0,767720,267598,0,674599][i]
        assert bool(z)==row['has_F3_certificate']
        if not z:
            # Inconclusive Macaulay test. Exhibit actual rank-six members over Qbar.
            M,a=(X,-8) if i==0 else (Y,4*S.sqrt(2))
            W=M-a*S.eye(8)
            assert W.rank()==6
            print('  rank-six obstruction at',('X' if i==0 else 'Y'),'minus',a,'times I')
            continue
        # K(t) = 0 + (X+t Y); u=P_u=e_0. Test whether Y u belongs to
        # im(X+tY) at a singular parameter using column replacements.
        U=X+t*Y
        f=S.Poly(U.det(method='domain-ge'),t,domain=S.QQ)
        assert not f.is_zero
        common=f.sqf_part()
        for j in range(8):
            V=U.copy();V[:,j]=Y[:,0]
            common=S.gcd(common,S.Poly(V.det(method='domain-ge'),t,domain=S.QQ))
        special=Y.rank()==7 and Y.row_join(X[:,0]).rank()==8
        assert f.degree()==f.sqf_part().degree()==8 and common.degree()==0 and not special
        assert S.Matrix.diag(S.zeros(4),X+t*Y).row_join(B).rank()==9
        print('  det(X+tY) =',S.factor(f.as_expr()))
        print('  rank-seven geometric points with Lambda line, affine',
              f.sqf_part().degree()-common.degree(),'infinite',int(special),'generic augmented rank 9')
if __name__=='__main__':run()
