"""Independent item 145 checks on frozen inputs. No hunt or frame generation."""
from pathlib import Path
from itertools import combinations
import csv, json, lzma, re
import sympy as S

if not __debug__:
    raise SystemExit('Assertions are required')
base = Path(__file__).resolve().parents[1]/'inputs'
logs = base/'logs/A35'
a28 = base/'scripts/A28'
prev = base/'previous'
H = S.Matrix(12,12,list(map(int,(a28/'h12.txt').read_text().split())))
sigs = [list(map(int,line.split())) for line in (a28/'sig.txt').read_text().splitlines() if line.strip()]
I = S.eye(12)
G = S.diag(*([1]*4+[-1]*8))
P = I[:,0]+I[:,4]
assert H*H.T==12*I and set(H)=={-1,1}
assert len(sigs)==5 and all(all(j!=i and s[j]==i for i,j in enumerate(s)) for s in sigs)
exceptions = lzma.decompress((prev/'exceptions.txt.xz').read_bytes()).decode().splitlines()
assert len(exceptions)==126784

def left(n):
    # Oriented multiplication triples, distinct from the recursive construction.
    B=[S.eye(n)]+[S.zeros(n) for i in range(1,n)]
    for i in range(1,n):
        B[i][i,0]=1
        B[i][0,i]=-1
    for tr in ('123','145','176','246','257','347','365'):
        if max(map(int,tr))>=n:
            continue
        for r in range(3):
            i,j,k=map(int,tr[r:]+tr[:r])
            B[i][k,j]=1
            B[j][k,i]=-1
    for i,M in enumerate(B):
        for j,N in enumerate(B):
            assert M.T*N+N.T*M==2*int(i==j)*S.eye(n)
    return B

basis=[S.diag(M,S.zeros(8)) for M in left(4)]+[S.diag(S.zeros(4),M) for M in left(8)]
def forms(row,s,pi,C):
    assert list(map(int,exceptions[row].split()))==[s,*pi]
    assert s==2 and sorted(pi)==list(range(12))
    assert C*C.T==I and set(C)<={0,1,-1} and C[:4,4:]==S.zeros(4,8)
    X=H[:,pi]
    mats=[C*L*C.T*X for L in basis]
    assert mats[0]+mats[4]==X
    def gram(mark):
        R=S.Matrix(12,12,lambda i,j:mats[j][i,mark[i]])
        return R.T*R-12*basis[0]
    return G,gram(list(range(12))),gram(sigs[s])

def labelled_records():
    rows=[int(r['source_line'])-1 for r in csv.DictReader((prev/'rows.tsv').open(),delimiter='\t') if r['compressed']=='0']
    assert len(set(rows))==len(rows)==16
    assert rows==[json.loads(r)['row'] for r in (logs/'ident16.log').read_text().splitlines()[:16]]
    for row in rows:
        s,*pi=map(int,exceptions[row].split())
        yield 'identity',row,s,pi,I
    names=sorted((logs/'hunt2C').glob('seed*.log'),key=lambda f:int(f.stem[4:]))
    assert len(names)==33
    reports=[]
    for line in (logs/'witness_all.log').read_text().splitlines():
        prefix,r=line.split(' ',1)
        reports.append((int(re.fullmatch(r'h_([0-9]+)\.log',prefix)[1]),json.loads(r)))
    assert len(reports)==15
    seen=set()
    for fname in names:
        seed=int(fname.stem[4:])
        for line in fname.read_text().splitlines()[1:]:
            r=json.loads(line)
            if r['direct']!=0:
                continue
            row=r['row']
            assert row in rows and r['o']['g3'] and not r['o']['comp']
            assert reports.pop(0)==(seed,dict(row=row,Kv_zero=True,Kq_zero=True,rank_Ku=4,I_dim=2,
                    isotropy=[0,0,0],v_in_T=True,proves_generic_failure=True))
            C=S.Matrix(r['C'])
            assert set(C)<={0,1,1000002}
            C=C.applyfunc(lambda x:-1 if x==1000002 else x)
            key=(row,tuple(C))
            assert key not in seen
            seen.add(key)
            yield 'seed'+str(seed),row,r['s'],r['Pm'],C
    assert not reports and len(seen)==15 and len({r for r,_ in seen})==10
    # Preexisting note 35 recovery, no seed regeneration.
    prior=json.loads((prev/'unresolved.json').read_text())
    assert (prior['row_zero_based'],prior['seed'],prior['slot_zero_based'])==(73493,51,9)
    assert (73493,tuple(S.Matrix(prior['C']))) not in seen
    print('PASS 15 records, 10 labelings, previous seed 51 placement separate')
    yield 'previous51',73493,prior['sigma_index'],prior['pi'],S.Matrix(prior['C'])

t=S.Symbol('t')
def line_rank(X,Y,k):
    # Upper bound by degree-(k+1) minors, using k+2 distinct affine parameters.
    for i in range(k+2):
        assert (X+i*Y).rank()==k
    # Lower bound on the full geometric line, by the unit ideal in the finite chart.
    g=None
    for indices in combinations(range(X.rows),k):
        q=S.Poly((X+t*Y).extract(indices,indices).det(method='berkowitz'),t,domain=S.QQ)
        if q.is_zero:
            continue
        g=q if g is None else g.gcd(q)
        if g.degree()==0:
            break
    assert g is not None and g.degree()==0 and Y.rank()==k

def verify(name,row,s,pi,C):
    G,M,N=forms(row,s,pi,C)
    if name=='previous51':
        prior=json.loads((prev/'unresolved.json').read_text())
        assert [G,M,N]==[S.Matrix(prior[k]) for k in ('F0','FD','FA')]
    D,A=M+8*G,N+8*G
    assert D.trace()==A.trace()==0
    assert all((P.T*F*P)[0]==0 for F in (G,M,N))
    assert all(F[:4,:]==S.zeros(4,12) and F[:,:4]==S.zeros(12,4) for F in (D,A))
    gradients=S.Matrix.hstack(G*P,M*P,N*P).T
    assert gradients.rank()==3
    T=S.Matrix.hstack(*gradients.nullspace())
    assert T.cols==9 and gradients*T==S.zeros(3,9)
    R=[T.T*F*T for F in (G,D,A)]
    assert S.Matrix.hstack(*[K.reshape(81,1) for K in R]).rank()==3
    assert R[0].rank()==8 and (3*R[0]-7*(R[1]-8*R[0])+11*(R[2]-8*R[0])).rank()==8
    # Verify the 3+5 splitting of the quotient and its restricted norm block.
    J=I[:,1:4]
    W=S.Matrix.hstack(*(gradients[:,5:].nullspace()))
    W=I[:,5:]*W
    assert W.cols==5 and S.Matrix.hstack(P,J,W).rank()==9
    assert gradients*S.Matrix.hstack(P,J,W)==S.zeros(3,9)
    assert (W.T*G*W).rank()==5
    assert all(J.T*M*W==S.zeros(3,5) for M in (G,D,A))
    line_rank(D[4:,4:],A[4:,4:],4)
    line_rank(R[1],R[2],2)
    # Same nine free coordinates as witness.py. All products are exact rationals.
    v=T*S.Matrix([2,3,2,2,3,4,-2,-3,3])
    assert gradients*v==S.zeros(3,1)
    b=(v.T*A*v)[0]
    c=-(v.T*D*v)[0]
    assert (b,c)!=(0,0)
    K=b*D+c*A
    assert (v.T*K*v)[0]==0 and K[:4,:]==S.zeros(4,12)
    ku=K[4:,4:]
    W=S.Matrix.hstack(P[4:,:],v[4:,:])
    assert ku.rank()==4 and (ku*W).rank()==2
    assert W.T*ku*W==S.zeros(2)
    print(name,row,'(b,c)',b,c,'v',','.join(map(str,v)))
for frame in labelled_records():
    verify(*frame)
print('PASS F1, NC, full/restricted line ranks exactly 4/2 and point witnesses at 16 identity, 15 hunt2C and 1 prior frame')
