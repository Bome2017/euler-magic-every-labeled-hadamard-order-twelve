# Compare San's three-condition criterion with an explicit child search, at fixed root choices.
import sys,json,random,numpy as np
sys.path.insert(0,'.'); import flag as fl
seed,n,N,pr=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4])
random.seed(seed); fl.setp(pr)
def base(n): return random.choice(fl.pc.bases[n]) if n in fl.pc.bases else {28:fl.paley2(13)}[n]
from collections import Counter
tab=Counter(); k=0
while k<N:
    H=fl.pc.rand_equiv(base(n)); sig=fl.pc.rand_sig(n)
    if not fl.pc.regular(H,sig): continue
    k+=1
    for kind in ('aligned','random'):
        C=fl.signed_perm(n) if kind=='aligned' else fl.rand_orth(n)
        F,_=fl.forms(H,sig,C)
        if fl.rank([M@fl.E%pr for M in F])<3: tab[(kind,'gradient dependent at this frame')]+=1; continue
        for r in range(3):
            v,R=fl.rand_root(F); c=fl.crit3(F,v,R); s=fl.flag_from_root(F,v,R)
            tab[(kind,c,'child search '+('found' if s else 'none'))]+=1
print(json.dumps(dict(seed=seed,n=n,labelings=N,p=pr,tally={' | '.join(k_):v for k_,v in sorted(tab.items())})),flush=True)
