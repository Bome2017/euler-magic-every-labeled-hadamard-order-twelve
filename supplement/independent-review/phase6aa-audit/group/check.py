"""Order-12 Hadamard coverage and involution orbits. CPython 3.10+, standard library."""
from pathlib import Path
from itertools import combinations, permutations, product
from math import factorial, comb, prod
from collections import Counter
import hashlib
import json
import sys

if not __debug__:
    raise SystemExit("Enable assertions")
here = Path(__file__).resolve().parent
inputs = (Path(sys.argv[1]) if len(sys.argv) > 1 else here.parent/'inputs/scripts/A28')
I = tuple(range(12))

def dot(x, y):
    return sum(a*b for a,b in zip(x,y,strict=True))

def hadamard(H):
    return len(H)==12 and all(len(r)==12 and all(abs(v)==1 for v in r) for r in H) and \
           all(dot(x,y)==0 for x,y in combinations(H,2))

def paley():
    residues = {i*i%11 for i in range(1,11)}
    H = [[1]*12] + [[-1]+[1 if a==b or (b-a)%11 in residues else -1
                             for b in range(11)] for a in range(11)]
    assert hadamard(H)
    assert sum(H,[]) == list(map(int,(inputs/'h12.txt').read_text().split()))
    print("PASS explicit Paley I representative and full sign Gram")
    return H

def bits(indices):
    return sum(1<<k for k in indices)

def classify(H):
    # After dephasing, store each row other than row zero by a 6-subset on
    # the 11 remaining columns. Two rows are orthogonal iff intersection size 3.
    A,B = bits(range(6)),bits([0,1,2,6,7,8])
    rows = [x for x in range(1<<11) if x.bit_count()==6]
    candidates = [x for x in rows if (x&A).bit_count()==(x&B).bit_count()==3]
    assert len(rows)==462 and len(candidates)==82
    depth = [0]*10
    def extend(prefix, pool):
        depth[len(prefix)] += 1
        if len(prefix)==9:
            yield prefix
            return
        for j,x in enumerate(pool):
            yield from extend(prefix+(x,), [y for y in pool[j+1:] if (x&y).bit_count()==3])

    families = set(extend((),candidates))
    assert len(families)==depth[9]==72
    print("Increasing extension counts", depth)
    for family in families:
        rows = [A,B]+list(family)
        assert all((x&y).bit_count()==3 for x,y in combinations(rows,2))
        assert hadamard([[1]*12]+[[1]+[1-2*((x>>i)&1) for i in range(11)] for x in rows])

    def signature_vectors(u,v):
        return tuple(tuple(i for i in range(11) if ((u>>i)&1,(v>>i)&1)==s)
                     for s in product(range(2),repeat=2))
    def permute(p,word):
        # p[old] is the new site of an old column.
        return bits(p[i] for i in range(11) if word>>i&1)

    # Normalize this specific H, then map its rows 1,2 to A,B.
    normalized = [bits(i-1 for i in I[1:] if H[r][i]*H[r][0]*H[0][i]*H[0][0]<0)
                  for r in I[1:]]
    cells=signature_vectors(A,B)
    old=signature_vectors(*normalized[:2])
    assert [len(c) for c in cells]==[2,3,3,3] and list(map(len,old))==list(map(len,cells))
    def mapping(source,target):
        result=dict(zip(sum(source,()),sum(target,()),strict=True))
        assert sorted(result)==sorted(result.values())==list(range(11))
        return result
    p=mapping(old,cells)
    assert [permute(p,x) for x in normalized[:2]]==[A,B]
    seed=tuple(sorted(permute(p,x) for x in normalized[2:]))
    assert seed in families
    transport=Counter()
    for target in product(*(permutations(c) for c in cells)):
        p=mapping(cells,target)
        assert permute(p,A)==A and permute(p,B)==B
        transport[tuple(sorted(permute(p,x) for x in seed))]+=1
    assert set(transport)==families and set(transport.values())=={6} and sum(transport.values())==432
    print("PASS 72 unordered completions, one orbit of 432 cell permutations, each repeated 6 times")
    # Count all matrices and obtain an independent upper bound on the row projection.
    dephased = comb(11,6)*comb(6,3)*comb(5,3)*len(families)*factorial(9)
    assert dephased==60480*factorial(11)
    all_H=dephased*(1<<23)
    monomial=(1<<12)*factorial(12)
    assert monomial**2==190080*all_H
    print("Dephased ordered matrices",dephased,"labeled sign matrices",all_H)
    print("Full signed stabilizer 190080, row-image upper bound 95040")
    return monomial**2//(2*all_H)

def automorphism(H,g,c,r,s):
    return (tuple(sorted(g))==tuple(sorted(c))==I and len(r)==len(s)==12 and
            all(abs(x)==1 for x in r+s) and
            all(H[g[i]][c[j]]==r[i]*s[j]*H[i][j] for i in I for j in I))

def compose(p,q):
    return bytes(p[v] for v in q)

def signed_group(H,limit):
    file=here/'generators.json'
    print('Generator file SHA-256',hashlib.sha256(file.read_bytes()).hexdigest())
    gens=[]
    for item in json.loads(file.read_text()):
        g,c=bytes(item['g']),bytes(item['colmap'])
        r,s=tuple(item['rowsign']),tuple(item['colsign'])
        assert automorphism(H,g,c,r,s)
        assert not automorphism(H,g,c,r,(-s[0],)+s[1:])
        gens.append((g,c,r,s))
    assert len(gens)==2
    # Keep a normalized lift for each row permutation and check all generator edges.
    identity=bytes(I)
    lifts={identity:(identity,(1,)*12,(1,)*12)}
    queue=[identity]
    for a in queue:
        b,x,y=lifts[a]
        for g,c,r,s in gens:
            u,v=compose(g,a),compose(c,b)
            sign=r[a[0]]*x[0]
            R=tuple(sign*r[j]*t for j,t in zip(a,x))
            S=tuple(sign*s[j]*t for j,t in zip(b,y))
            if u not in lifts:
                assert R[0]==1 and automorphism(H,u,v,R,S)
                queue.append(u)
                lifts[u]=(v,R,S)
            else:
                assert lifts[u]==(v,R,S)
    assert len(queue)==len(lifts)==limit==95040
    print('PASS 2 exact monomial generators, 95040 distinct row permutations and normalized lifts')
    print('PASS 190080 closure transitions, corrupted sign rejected')
    return lifts

def matchings(points):
    if not points:
        yield {}
        return
    p=points[0]
    for j,q in enumerate(points[1:],1):
        for m in matchings(points[1:j]+points[j+1:]):
            yield {p:q,q:p,**m}

def involution(x):
    return sorted(x)==list(I) and all(i!=x[i] and x[x[i]]==i for i in I)

def conjugate(g,s):
    result=bytearray(12)
    for i,j in enumerate(g):
        result[j]=g[s[i]]
    return bytes(result)

def matching_orbits(group):
    spec=json.loads((inputs/'sigma_reps.json').read_text())
    reps=[bytes(r) for r in spec['reps']]
    assert [list(r) for r in reps]==[list(map(int,x.split())) for x in (inputs/'sig.txt').read_text().splitlines()]
    allsig={bytes(m[i] for i in I) for m in matchings(I)}
    assert len(allsig)==prod(range(1,12,2))==10395 and all(involution(x) for x in allsig)
    assert not involution(bytes(I))
    seen=set()
    sizes=[]
    for s in reps:
        assert s in allsig and s not in seen
        counts=Counter(conjugate(g,s) for g in group)
        assert allsig.issuperset(counts) and seen.isdisjoint(counts)
        assert len(set(counts.values()))==1 and counts[s]*len(counts)==len(group)
        print('Orbit',len(sizes),'size',len(counts),'stabilizer',counts[s])
        sizes.append(len(counts))
        seen.update(counts)
    assert seen==allsig and sizes==spec['sizes']==[5940,1584,1980,495,396]
    print('PASS disjoint exact cover of all',len(allsig),'fixed-point-free involutions')
    print('Reduced pairs before any residual symmetry',len(reps)*factorial(12))

if __name__=='__main__':
    H=paley()
    limit=classify(H)
    group=signed_group(H,limit)
    matching_orbits(group)
