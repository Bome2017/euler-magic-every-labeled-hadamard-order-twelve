"""New joint test only on the frozen note 33/34 identity index.
Use the accepted finite-X8 entries directly. No generation of labelings."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from geometry import *
if not __debug__:raise SystemExit("assertions required")
raw=(src/'previous/index.txt').read_bytes()
assert hashlib.sha256(raw).hexdigest()=='b7cd6a837036fedc0341f2cd9b1345340240ce18e9709c6deea753bf1b3f1010'
total=Counter();n=0
for line in raw.splitlines():
    orbit,*v=map(int,line.split())
    pi=v[:12]
    count,comp,cr,x8=v[12:]
    if x8:
        # B is a subset of X8. No recomputation of the prior certificate.
        fin=True
    else:
        n+=1
        F=forms(H[:,pi],sig[orbit],I)
        G,D,A,Q,T,d=tangent(F)
        assert comp==(d<3)
        o=rank_loci(G,D,A,Q,T)
        assert not o['X8_finite']
        fin=o['B_finite']
    total[bool(comp),bool(x8),fin]+=count
assert n==196
assert total=={(True,True,True):904,(True,False,True):496,
               (True,False,False):1056,(False,False,False):16}
log=json.loads((src/'logs/A34/negB.log').read_text())
reported={}
for k,v in log['tally'].items():
    if k=='g3 false':continue
    d=json.loads(k)
    assert not d['applies']
    reported[d['comp'],d['X8fin'],d['Bfin']]=v
assert total==reported
print('PASS accepted finite-X8 entries reused, remaining distinct triples tested',n)
print('weighted (compression, X8 finite, B finite)',sorted(total.items()))
