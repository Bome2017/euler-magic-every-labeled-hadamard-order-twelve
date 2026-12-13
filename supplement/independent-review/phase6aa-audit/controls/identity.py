"""Item 118. Exact obstructions and deterministic replay of the archived seed-3 control."""
from collections import Counter
import json, sys, tempfile, subprocess, shutil
from pathlib import Path
from itertools import product, combinations
import sympy as sp

if not __debug__: raise RuntimeError('assertions are required')
N=Path(__file__).resolve().parents[1]/'inputs'
L=N/'logs/A30'
S=N/'scripts/A30'
I=range(12)
H=sp.Matrix(12,12,list(map(int,(N/'scripts/A28/h12.txt').read_text().split())))
sig=[list(map(int,l.split())) for l in (N/'scripts/A28/sig.txt').read_text().splitlines()]
assert H*H.T==12*sp.eye(12) and all(abs(h)==1 for h in H)
assert len(sig)==5 and all(sorted(a)==list(I) and all(i!=a[i] and a[a[i]]==i for i in I) for a in sig)
samples=[json.loads(line) for line in (L/'identity_frame_fallbacks.log').read_text().splitlines()]
cases=[dict(si=1,Pm=[2,0,4,7,1,6,5,11,3,9,10,8])]+[r for sample in samples for r in sample['examples']]
assert len(cases)==6 and len({(c['si'],tuple(c['Pm'])) for c in cases})==6
assert len(samples)==4
tallies=Counter()
for sample in samples:
    assert sample['sampled']==50 and sample['fallback_lines']==126784
    counts=sample['tally']
    assert sum(v for k,v in counts.items() if k.startswith('grad='))==50
    tallies.update(counts)
assert sum(v for k,v in tallies.items() if k.startswith('grad=2 '))==195
assert tallies['grad=3 min_rank=2 crit3=rankT1']==4
assert tallies['grad=3 min_rank=4 crit3=G_P|S=0']==1
print('Recorded four samples of 50, gradient-rank counts 195 and 5, five explicit exceptions')

P=sp.Matrix([int(i in (0,4)) for i in I])
G=sp.diag(*[1]*4,*[-1]*8)
Q=(G+sp.eye(12))/2
def generators():
    M=[sp.zeros(12,12) for _ in I]
    for offset,size in [(0,4),(4,8)]:
        for b in range(size):
            M[offset][offset+b,offset+b]=1
            if b:
                M[offset+b][offset+b,offset]=1
                M[offset+b][offset,offset+b]=-1
        for row in ['123','145','176','246','257','347','365']:
            if size==4 and row!='123':continue
            for j in range(3):
                a,b,c=map(int,row[j:]+row[:j]);a+=offset;b+=offset;c+=offset
                M[a][c,b]=1; M[b][c,a]=-1
    for i in I:assert M[i]*M[i].T==(Q if i<4 else sp.eye(12)-Q)
    for i,j in combinations(I,2): assert M[i]*M[j].T+M[j]*M[i].T==sp.zeros(12,12)
    return M

B=generators()
def forms(case,C=sp.eye(12)):
    assert sorted(case['Pm'])==list(I) and C*C.T==sp.eye(12)
    X=H[:,case['Pm']]
    mats=[C*m*C.T*X for m in B]
    F=[G];ambient=[]
    for mark in (I,sig[case['si']]):
        A=sp.Matrix([[m[i,mark[i]] for m in mats] for i in I])
        F.append(A.T*A-12*Q)
        ambient.append([X[i,mark[i]]*X[j,mark[i]]-X[j,mark[j]]*X[i,mark[j]] for i,j in combinations(I,2)])
    assert sp.Matrix(ambient).rank()==2
    assert all(M==M.T and (P.T*M*P)[0]==0 for M in F)
    return F
def rows(F,x):return sp.Matrix.hstack(*(M*x for M in F)).T
def exact(F,index):
    F0,D,A=F
    R=rows(F,P)
    assert R.rank()==3
    T=sp.Matrix.hstack(*R.nullspace())
    assert T.shape==(12,9) and T.rank()==9 and R*T==sp.zeros(3,9)
    assert D[:4,:4]==A[:4,:4]
    W=D[:4,:4]+12*sp.eye(4)
    assert W==(4*sp.eye(4) if index!=5 else sp.Matrix([[4,0,-4,0],[0,4,0,-4],[-4,0,4,0],[0,-4,0,4]]))
    K=D+16*G+A if index==2 else D-A
    rank=4 if index==2 else 2
    assert K.rank()==rank and K*P!=sp.zeros(12,1)
    assert T.T*K*T==sp.zeros(9,9) and (K*T).rank()==rank//2
    assert R.col_join((K*T).T).rank()==3
    if rank==2: assert (K*P).row_join(K*T).rank()==1
    # A fixed tangent verifies the generic failure stage separately.
    v=T*sp.Matrix(range(1,10))
    g=(v.T*F0*v)[0]
    assert g and R*v==sp.zeros(3,1)
    Hs=[g*M-(v.T*M*v)[0]*F0 for M in (D,A)]
    T1=rows(Hs,P).col_join(rows(Hs,v))
    r=T1.rank()
    assert r==(4 if rank==4 else 3)
    assert T1.col_join(rows([G],P)).rank()==4
    print('case',index,'W scalar',W==4*sp.eye(4),'K rank',rank,'compressed rank 0, fixed tangent ranks',r,4)
    if rank==4:print('rank-four control v',list(v),'F0(v)',g)

def pivots(M,p):
    """Fraction-free pivots modulo p, with no column swaps."""
    b={}
    for row in M:
        x=[v%p for v in row]
        for j in range(len(x)):
            if x[j]==0:continue
            if j not in b:
                b[j]=x
                break
            pivot=b[j]
            a,c=x[j],pivot[j]
            for k in range(j,len(x)):x[k]=(x[k]*c-pivot[k]*a)%p
    return b
def rank(M,p):return len(pivots(M,p))
def kernel(M,p):
    b=pivots(M,p);n=len(M[0]);A=[]
    for i in range(n):
        if i in b:continue
        x=[int(i==j) for j in range(n)]
        for j in sorted(b,reverse=True):
            x[j]=-sum(u*v for u,v in zip(b[j],x))*pow(b[j][j],-1,p)%p
        assert all(dot(r,x)%p==0 for r in M)
        A.append(x)
    return A
def dot(a,b):return sum(x*y for x,y in zip(a,b,strict=True))
def mv(M,x):return [dot(r,x) for r in M]
def combination(F,c):
    return [[dot(c,[M[i][j] for M in F]) for j in I] for i in I]
def ints(A):return [list(map(int,row)) for row in A.tolist()]
def scan(case,F,index,p=31):
    from itertools import chain
    R=ints(rows(F,P));Fi=list(map(ints,F))
    low=Counter();bf=0
    for c in chain([(1,0,0)],((i,1,0) for i in range(p)),((i,j,1) for i,j in product(range(p),repeat=2))):
        K=combination(Fi,c)
        r=rank(K,p)
        if r<=9:low[str(r)]+=1
        # dim image of R on ker K = rank [K;R] - rank K.
        if r==8: bf+=rank(K+R,p)!=r+2
    if index:
        assert dict(low)==case['rank_hist_low'] and bf==case['b_fail_points']
        assert min(map(int,low))==case['min_rank']
        assert case['grad_rank']==3 and not case['q_u_coupled']
        assert case['FD_q_scalar']==case['FA_q_scalar']==(index!=5)
        assert case['crit3']==({'G_P|S=0':6} if index==2 else {'rankT1':6})
    print('  mod 31 ranks <=9',sorted((int(k),v) for k,v in low.items()),'fail (b) at rank 8',bf)
    p=1000003
    assert rank(R,p)==3
    basis=kernel(R,p)
    K=combination(Fi,(16,1,1) if index==2 else (0,1,-1))
    r=rank(K,p);assert r==(4 if index==2 else 2)
    assert rank(R+[mv(K,x) for x in basis],p)==3
    if r==2:assert rank([mv(K,list(map(int,P)))]+[mv(K,x) for x in basis],p)==1

def counterexample():
    # Retain the seed-3 sequence exactly. Read-only wrappers capture the arguments
    # to the archived diagnostic. None of the callbacks consume random draws.
    with tempfile.TemporaryDirectory() as tmp:
        d=Path(tmp)
        for f in ('sig.txt','h12.txt'):shutil.copyfile(N/'scripts/A28'/f,d/f)
        shutil.copyfile(N/'scripts/A29/pencil.py',d/'pencil.py')
        (d/'flag.py').write_text((S/'flag.py').read_text().replace('/home/user/tc/A29/work/pencil.py','pencil.py'))
        (d/'counterex.py').write_text((S/'counterex.py').read_text().replace('/home/user/tc/A30/ex12/','./'))
        hook='''
import sys,runpy,json
sys.path.insert(0,'.')
import flag as fl
test=fl.crit3
build=fl.forms
controls=[]
def forms(H,s,C):
    controls.append([C.tolist(),[]])
    return build(H,s,C)
def check(F,v,R):
    controls[-1][1].append((v.tolist(),R.tolist()))
    return test(F,v,R)
fl.forms=forms
fl.crit3=check
runpy.run_path('counterex.py')
with open('calls.json','w') as out:json.dump(controls,out)
'''
        out=subprocess.check_output([sys.executable,'-I','-B','-c',hook],cwd=d)
        assert out==(L/'counterex.log').read_bytes()
        records=json.loads((d/'calls.json').read_bytes())
    assert len(records)==5 and not records[-1][1]
    print('PASS exact counterex.py stdout, 160 fixed seed-3 roots captured')
    p=1000003
    for n,(C,choices) in enumerate(records[:4]):
        assert len(choices)==40
        c=sp.Matrix(C).applyfunc(lambda x:-1 if x==p-1 else x)
        assert all(z in (-1,0,1) for z in c)
        assert (c==sp.eye(12))==(n==0)
        F=forms(cases[0],c)
        R=ints(rows(F,P));Fi=list(map(ints,F));e=list(map(int,P))
        assert rank(R,p)==3
        for v,r in choices:
            assert rank(r,p)==3 and not any(z%p for z in mv(R,v))
            G0,Fa,Fb=[combination(Fi,row) for row in r]
            val=lambda M:dot(mv(M,v),v)%p
            g=val(G0)
            assert g
            H1,H2=[combination([M,G0],[g,-val(M)]) for M in (Fa,Fb)]
            T1=[mv(M,x) for x in (e,v) for M in (H1,H2)]
            if n==0:
                assert rank(T1,p)<4
                continue
            assert rank(T1,p)==4 and rank(T1+[mv(G0,e)],p)==5
            T=kernel(T1,p)
            assert len(T)==8
            forms_S=[[dot(mv(M,x),y) for x in T for y in T] for M in (H1,H2)]
            assert rank(forms_S,p)==2
        print('  aligned frame',n,'det',int(c.det()),'40 rankT1 failures' if n==0 else '40 passes')

for i,case in enumerate(cases):
    F=forms(case)
    exact(F,i)
    scan(case,F,i)
counterexample()
