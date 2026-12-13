"""Optional reconstruction of the two supplied generators from five-entry prefixes."""
from pathlib import Path
import json,sys
if not __debug__: raise SystemExit("Enable assertions")
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here))
from check import I, paley, automorphism
H=paley()

def dephase(k,p):
    return [tuple(H[a][c]*H[a][k]*H[p[0]][k]*H[p[0]][c] for a in p) for c in I]

base=dephase(0,I)
ref={j:sorted(t[:j] for t in base) for j in range(5,13)}

def lift(p,k):
    v=dephase(k,p)
    if sorted(v)!=ref[len(p)]:return None
    if len(p)==12:
        c=[v.index(t) for t in base]
        r=[H[a][k]*H[i][0] for i,a in enumerate(p)]
        s=[H[p[0]][c[j]]*r[0]*H[0][j] for j in I]
        assert automorphism(H,p,c,r,s)
        return dict(g=p,colmap=c,rowsign=r,colsign=s)
    for t in I:
        if t not in p:
            z=lift(p+[t],k)
            if z:return z
    return None

def generate(prefix):
    for k in I:
        z=lift(prefix,k)
        if z:return z
    raise ValueError(prefix)

gens=[generate(p) for p in ([8,4,9,0,3],[4,0,6,9,2])]
assert json.dumps(gens)+'\n'==(here/'generators.json').read_text()
print('PASS both generators reconstructed from five-entry prefixes')
