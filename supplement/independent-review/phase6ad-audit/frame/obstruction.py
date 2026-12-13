"""Symbolic certificate for the unique unresolved placement, over Q.
Ranks of whole pencils follow from displayed polynomial minors, not a root sample."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from recover import *
import sympy as S
if not __debug__:raise SystemExit('assertions required')
data=(base/'unresolved.json').read_bytes()
assert hashlib.sha256(data).hexdigest()=='ab09acf05269d71fb4728ffe7ad2380e3e70b3cd57eb6c49e19ddac44e555288'
t=json.loads(data)
rec,=[r for r in records() if r['row']==t['row_zero_based'] and r['slot']==t['slot_zero_based']]
F,z=reconstruct(rec)
assert all(t[k]==v for k,v in z.items()) and rec['probes']==t['modular_probes']
G,D0,A0=[S.Matrix(t[k]) for k in ['F0','FD','FA']]
pt=S.Matrix(t['P'])
D=D0+8*G;A=A0+8*G
assert G==S.diag(*([1]*4+[-1]*8))
assert G**2==S.eye(12)
q=S.symbols('q0:4');u=S.symbols('u0:8');x=S.Matrix(q+u)
a,b,c=S.symbols('a b c')
K=b*D+c*A
assert K[:4,:]==S.zeros(4,12) and K.trace()==0
left=S.Matrix([u[0],u[1]+u[2],u[5]])
right=S.Matrix([u[1]-u[2],u[3],u[6]])
L=S.Matrix([[b,b-c,0],[0,c,-b],[-c,0,c-b]])
assert S.Matrix.vstack(left,right).jacobian(u).rank()==6
assert S.expand((x.T*K*x)[0]-8*(left.T*L*right)[0])==0
assert L.det().expand()==0
assert L.extract([0,1],[0,2]).det()==-b*b
assert L.extract([1,2],[0,1]).det()==c*c
polars=S.Matrix.hstack(G*pt,D*pt,A*pt).T
assert polars.rank()==3
assert polars*x==S.Matrix([q[0]-u[0],4*(u[1]-u[2]+u[3]),-4*u[3]])
T=S.Matrix.hstack(*polars.nullspace())
assert T.cols==9 and polars*T==S.zeros(3,9)
assert S.Matrix.hstack(*[(T.T*M*T).reshape(81,1) for M in [G,D,A]]).rank()==3
y=x.subs({q[0]:u[0],u[2]:u[1],u[3]:0})
assert polars*y==S.zeros(3,1)
assert S.expand((y.T*K*y)[0]-8*u[6]*(-2*b*u[1]+(c-b)*u[5]))==0
print('PASS original frame and exact matrices, independent gradients and restrictions')
print('K/8 bilinear matrix',L)
print('determinant zero, complementary witnesses -b^2, c^2')
print('rank 4 on the line, restriction rank 2, octonion trace zero')
# Off the line, every nonzero eigenvalue of the octonion part has
# algebraic multiplicity at most two. This works even at complex parameters.
w=S.Symbol('w')
assert S.expand((K[4:,4:]/4).charpoly(w).as_expr()-w**4*(w**2-3*b**2+2*b*c-3*c**2)**2)==0
print('PASS characteristic polynomial of the octonion block divided by four')
# The original ten probes also admit exact lifts through the three linear equations.
for j,trial in enumerate(t['modular_probes']):
    v=S.Matrix(trial['v'])
    assert all(x%p==0 for x in polars*v)
    v[0]=v[4];v[5]=v[6];v[7]=0
    assert polars*v==S.zeros(3,1)
    R=S.Matrix(trial['R'])
    assert R.det()%p
    B=[sum((R[i,k]*M for k,M in enumerate((G,D0,A0))),S.zeros(12)) for i in range(3)]
    val=[(v.T*M*v)[0] for M in B]
    assert val[0]%p
    H=[val[0]*B[i]-val[i]*B[0] for i in [1,2]]
    rows=S.Matrix.hstack(*(M*w for w in (pt,v) for M in H)).T
    aug=rows.col_join((B[0]*pt).T)
    assert rows.rank()==4 and aug.rank()==5
    U=S.Matrix.hstack(*rows.nullspace())
    assert U.cols==8
    dims=S.Matrix.hstack(*[(U.T*M*U).reshape(64,1) for M in H]).rank()
    assert dims==1 and trial['status']=='H1,H2 dependent on S'
print('PASS 10 rational lifts individually, four-row rank 4, five-row rank 5, child span dimension 1')
