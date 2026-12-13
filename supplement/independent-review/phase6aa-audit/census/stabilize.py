"""Derive the paired action on columns directly from two certified row permutations."""
from pathlib import Path
import json,sys
if not __debug__: raise SystemExit("enable assertions")
root=Path(__file__).resolve().parents[1]
src=root/'inputs/scripts/A28'
gen=json.loads((root/'group/generators.json').read_text())
H=list(map(int,(src/'h12.txt').read_text().split()))
H=[H[i:i+12] for i in range(0,len(H),12)]
I=tuple(range(12))
seq=json.loads((src/'sigma_reps.json').read_text())
ss=seq['reps']
assert list(map(int,(src/'sig.txt').read_text().split()))==sum(ss,[])
for s in ss:assert all(i!=s[i] and i==s[s[i]] for i in I)
assert all(sum(a*b for a,b in zip(H[i],H[j]))==12*(i==j) for i in I for j in I)
gens=[]
for item in gen:
    g,c,r,z=map(lambda k:tuple(item[k]),('g','colmap','rowsign','colsign'))
    assert sorted(g)==sorted(c)==list(I) and all(abs(v)==1 for v in r+z)
    assert all(H[g[i]][c[j]]==r[i]*z[j]*H[i][j] for i in I for j in I)
    gens.append((g,c))
G={I:I}; q=[(I,I)]
for r,k in q:
    for g,c in gens:
        a=tuple(g[i] for i in r)
        b=tuple(c[i] for i in k)
        if a not in G:
            G[a]=b
            q.append((a,b))
        assert G[a]==b
assert len(q)==95040
folder=Path(sys.argv[1])
for idx,s in enumerate(ss):
    stab=[(g,c) for g,c in q if all(s[g[i]]==g[s[i]] for i in I)]
    assert len(stab)*seq['sizes'][idx]==95040
    assert stab[0]==(I,I)
    with (folder/f'{idx}.txt').open('w') as out:
        print(*(v for row in H for v in row),file=out)
        print(*s,file=out)
        print(len(stab),file=out)
        for g,c in stab:
            print(*(g.index(i) for i in I),*c,file=out)
    print('orbit',idx,'stabilizer',len(stab))
