"""Independent integer and polynomial checks for both withdrawn-conjecture examples.
No upstream computation or random draws. All matrix ranks are in characteristic zero."""
from pathlib import Path
import hashlib, json
import sympy as sp

if not __debug__:
    raise SystemExit('Run without -O')
raw=(Path(__file__).resolve().parent/'examples.json').read_bytes()
assert hashlib.sha256(raw).hexdigest()=='31b2eb33081342b9a92a68eac1d5c8edf282ce90c998275d5fd7dd16c35d3c12'
data=json.loads(raw)
b,c,t=sp.symbols('b c t')
I=sp.eye(8)
J=sp.zeros(8)
J[4:,:4]=sp.eye(4)
J[:4,4:]=-sp.eye(4)
assert J.T==-J and J**2==-I

def exact_rank(cols):
    # Row reduction of a rational matrix with integer entries.
    H=sp.Matrix.hstack(*(M.reshape(M.rows*M.cols,1) for M in cols))
    return H.to_DM().to_field().rank()

def dimensions(A,B):
    comm=[]
    for i in range(8):
        for j in range(8):
            E=sp.zeros(8);E[i,j]=1
            comm.append((E*A-A*E).col_join(E*B-B*E))
    dim=64-exact_rank(comm)
    level=words=[I]
    for _ in range(6):
        level=[X*M for X in level for M in (A,B)]
        words=words+level
    assert len(words)==127
    return dim,exact_rank(words)

def verify(name):
    frame={k:sp.Matrix(m) for k,m in data[name].items()}
    assert all(M.shape==(8,8) and all(v.is_Integer for v in M) for M in frame.values())
    A,B=frame['A'],frame['B']
    assert A==A.T and B==B.T and exact_rank([A,B])==2
    dim,span=dimensions(A,B)
    print(name,'commutant dimension',dim,'word span through length six',span)
    K=b*A+c*B
    f=sp.Poly(K.charpoly(t).as_expr(),t,b,c,domain=sp.ZZ)
    if name=='R':
        assert (dim,span)==(2,32)
        assert A*J==J*A and B*J==J*B
        X=K[:4,:4];Y=K[4:,:4]
        assert K[4:,4:]==X==X.T and K[:4,4:]==-Y==Y.T
        H=X+sp.I*Y
        g=sp.Poly(H.charpoly(t).as_expr(),t,b,c,domain=sp.ZZ)
        assert g.degree(t)==4 and f==g*g
        print('R characteristic polynomial equals a quartic square over Z[b,c]')
    else:
        assert (dim,span)==(1,64)
        S=frame['S'];A0=frame['A0'];B0=frame['B0']
        assert S.det()!=0 and S.det()%1000003!=0
        assert S.T*A0*S==A and S.T*B0*S==B
        C=sp.Matrix([[0,b,c],[b,0,0],[c,0,0]])
        R=b*A0[6:,6:]+c*B0[6:,6:]
        assert sp.diag(C,C,R)==b*A0+c*B0
        v=sp.Matrix([0,c,-b])
        assert C*v==sp.zeros(3,1)
        Z=sp.zeros(8,2);Z[:3,0]=v;Z[3:6,1]=v
        assert (K*S.inv()*Z).applyfunc(sp.expand)==sp.zeros(8,2)
        assert all(m[0]>=2 for m in f.monoms()) and any(m[0]==2 for m in f.monoms())
        assert sp.expand(R.det())!=0
        print('S congruence determinant',S.det(),'trailing determinant',sp.expand(R.det()))
        print('S two moving kernel vectors, generic nullity two, characteristic polynomial divisible by t^2')
        shift=1+max(sum(abs(a) for a in M.row(j)) for M in (A,B) for j in range(8))
        for U in (A+shift*I,B+shift*I):
            assert all(U[:k,:k].det()>0 for k in range(1,9))
        print('S positive definite shift verified by leading principal minors',shift)

for name in ('R','S'):
    verify(name)
print('PASS both exact examples')
