"""Certify absence of a successful regular full flag at C=I on given order-12 rows.
Input: one whitespace-separated row per reduced pair, si then P[0] through P[11].
All arithmetic is rational via unbounded Python integers. No modular tests."""
from pathlib import Path
import sys
from itertools import combinations
from collections import Counter
from math import gcd
from hashlib import sha256
if not __debug__:raise RuntimeError("assertions required")
root=Path(__file__).resolve().parents[1]/'inputs/scripts/A28'
n=12
I=range(n)
h=list(map(int,(root/'h12.txt').read_text().split()))
assert len(h)==144 and set(h)=={1,-1}
H=[h[i*n:i*n+n] for i in I]
sigs=[list(map(int,s.split())) for s in (root/'sig.txt').read_text().splitlines()]
assert len(sigs)==5 and all(sorted(t)==list(I) and all(t[i]!=i and t[t[i]]==i for i in I) for t in sigs)
def dot(x,y):
    return sum(a*b for a,b in zip(x,y,strict=True))
def times(A,x):
    return [dot(row,x) for row in A]
assert all(dot(H[i],H[j])==12*(i==j) for i in I for j in I)
# Signed basis multiplication. For each output row i and variable b, record
# the unique source row and sign, with b confined to i's own block.
ops=[{} for i in I]
for o,r in [(0,4),(4,8)]:
    for j in range(r):
        ops[o+j][o]=(o+j,1)
        if j:
            ops[o+j][o+j]=(o,1)
            ops[o][o+j]=(o+j,-1)
    for line in ['123','145','176','246','257','347','365']:
        if r==4 and line!='123':continue
        for j in range(3):
            a,b,c=[o+int(t) for t in line[j:]+line[:j]]
            ops[c][a]=(b,1)
            ops[c][b]=(a,-1)
for i,row in enumerate(ops):
    block=list(range(4)) if i<4 else list(range(4,12))
    assert sorted(row)==sorted(a for a,s in row.values())==block
    assert all(abs(s)==1 for _,s in row.values())
# One nibble per within-block off-diagonal Gram cell. Each row contributes
# bit 1 for product +1 and bit 0 for -1 in the active block. At most 8 addends.
edges=[(i,j) for i,j in combinations(I,2) if (i<4)==(j<4)]
imag=[4*k for k,(i,j) in enumerate(edges) if i in (0,4)]
assert len(edges)==34 and len(imag)==10 and imag[:3]==[0,4,8]
def digits(i,j):
    x={b:s*H[k][j] for b,(k,s) in ops[i].items()}
    return sum((x[a]==x[b])<<(4*t) for t,(a,b) in enumerate(edges) if a in x)
lookup=[[digits(i,j) for j in I] for i in I]
P=[int(i in (0,4)) for i in I]
G=[[int(i==j)*(1 if i<4 else -1) for j in I] for i in I]
def polar(code):
    return [2*((code>>s)&15)-(4 if s<12 else 8) for s in imag]
def unpack(code):
    F=[[-8*t for t in row] for row in G]
    for k,(i,j) in enumerate(edges):
        F[i][j]=F[j][i]=2*((code>>(4*k))&15)-(4 if i<4 else 8)
    return F
def primitive(x):
    d=gcd(*x)
    if not d:return x
    if next(a for a in x if a)<0:d=-d
    return [a//d for a in x]
def rank_basis(rows):
    piv={}
    for r in rows:
        x=list(r)
        for j in range(len(x)):
            if not x[j]:continue
            if j not in piv:
                piv[j]=primitive(x)
                break
            w=piv[j]
            x=primitive([w[j]*a-x[j]*b for a,b in zip(x,w,strict=True)])
    return piv
def kernel(A):
    piv=rank_basis(A)
    out=[]
    for i in range(len(A[0])):
        if i in piv:continue
        x=[int(i==j) for j in range(len(A[0]))]
        for j in sorted(piv,reverse=True):
            r=piv[j];t=dot(r,x)
            x=[a*r[j] for a in x]
            x[j]=-t
        out.append(primitive(x))
    assert all(not any(times(A,x)) for x in out)
    assert len(rank_basis(out))==len(out)
    return out
def compress(F,cols):
    return [dot(row,col) for x in cols for row in [times(F,x)] for col in cols]
def classify(d,a):
    F=[G,unpack(d),unpack(a)]
    gradients=[times(M,P) for M in F]
    assert all(dot(g,P)==0 for g in gradients)
    for code,g in zip((d,a),gradients[1:]):
        assert [g[j] for j in I if j not in (0,4)]==polar(code)
    T=kernel(gradients)
    assert len(T)==9
    deps=kernel(list(zip(*(compress(M,T) for M in F),strict=True)))
    # One nonzero relation is enough. Verify its matrix and full action on T.
    if not deps:
        # The twelve-variable net has a two-dimensional subspace in rank <=4.
        # Six directions certify every homogeneous 5-minor of this pencil.
        M,N=[[[a+8*b for a,b in zip(r,g)] for r,g in zip(A,G)] for A in F[1:]]
        ranks=[]
        for a,b in [(1,0),(0,1),(1,1),(1,-1),(2,1),(2,-1)]:
            ranks.append(len(rank_basis([[a*x+b*y for x,y in zip(u,v)] for u,v in zip(M,N)])))
        if max(ranks)<=4:return ('low rank pencil',)
        return ('NO RELATION',)
    c=deps[0]
    K=[[dot(c,[M[i][j] for M in F]) for j in I] for i in I]
    r=len(rank_basis(K))
    assert 0<r<=6
    assert not any(compress(K,T))
    KT=[times(K,x) for x in T]
    assert len(rank_basis(gradients+KT))==3
    if r==2:assert len(rank_basis(KT+[times(K,P)]))==1
    return (tuple(c),r,len(deps))
def main():
    tally=Counter(); frames=Counter();cache={}; seen=set();hist=Counter()
    data=Path(sys.argv[1]).read_bytes()
    for line in data.splitlines():
        ix,*perm=map(int,line.split())
        assert ix in range(5) and sorted(perm)==list(I)
        key=bytes([ix,*perm]);assert key not in seen
        seen.add(key)
        d=sum(row[k] for row,k in zip(lookup,perm))
        a=sum(row[perm[j]] for row,j in zip(lookup,sigs[ix]))
        x,y=polar(d),polar(a)
        j=next((k for k in range(10) if x[k] or y[k]),None)
        if j is None:r=1
        elif all(x[j]*b==y[j]*z for z,b in zip(x,y)):r=2
        else:r=3
        tally[(ix,r)]+=1;frames[r]+=1
        if r!=3:continue
        if (d,a) not in cache:cache[d,a]=classify(d,a)
        hist[cache[d,a]]+=1
    print('unique rows',len(seen),'input SHA-256',sha256(data).hexdigest())
    for i in range(5):
        print('orbit',i,'identity gradient ranks 1, 2, 3',*(tally[i,j] for j in (1,2,3)))
    print('total identity gradient ranks 1, 2, 3',*(frames[j] for j in (1,2,3)))
    print('exact distinct gradient-rank-three triples',len(cache))
    for s,w in sorted(hist.items(),key=lambda kv:str(kv[0])):
        print('relation / matrix rank / kernel dimension',s,'multiplicity',w)
    assert not hist['NO RELATION',]
    print('PASS all inputs obstructed at identity by gradient, compression or low rank pencil')
if __name__=='__main__':main()
