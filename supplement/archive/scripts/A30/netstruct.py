# Structure of the net N=<F0,FD,FA> at a frame: gradient rank at e, rank strata over P^2(F_p),
# whether the q-blocks of FD, FA are scalar, and condition (b) at every rank-8 member:
#   (b) the map N -> (ker K)^*, K' |-> B_K'(e, .)|ker K has kernel exactly <K>.
# Then San's three-condition criterion at random root choices (at a large prime).
import sys,random,json,numpy as np
sys.path.insert(0,'.'); import flag as fl
from collections import Counter
BIG=1000003; SMALL=int(sys.argv[5]) if len(sys.argv)>5 else 31
def pts(p):
    yield (1,0,0)
    for a in range(p): yield (a,1,0)
    for a in range(p):
        for b in range(p): yield (a,b,1)
def analyze(H,sig,C,roots=4):
    out={}
    fl.setp(SMALL); F,_=fl.forms(H,sig,C); p=SMALL
    out['q_u_coupled']=any(np.any(M[:4,4:]%p) for M in F)
    out['FD_q_scalar']=bool(np.all((F[1][:4,:4]-F[1][0,0]*np.eye(4,dtype=np.int64))%p==0))
    out['FA_q_scalar']=bool(np.all((F[2][:4,:4]-F[2][0,0]*np.eye(4,dtype=np.int64))%p==0))
    hist=Counter(); bfail=0
    for l in pts(p):
        K=sum(c*M for c,M in zip(l,F))%p; r=fl.rank(K); hist[r]+=1
        if r==8:
            kb=np.array(fl.kernel(K),dtype=np.int64).T
            rows=[(M@fl.E%p)@kb%p for M in F]
            if fl.rank(rows)!=2: bfail+=1
    out['rank_hist_low']={k:v for k,v in hist.items() if k<=9}; out['min_rank']=min(hist); out['b_fail_points']=bfail
    fl.setp(BIG); F,_=fl.forms(H,sig,C)
    out['grad_rank']=fl.rank([M@fl.E%BIG for M in F])
    out['crit3']=Counter()
    if out['grad_rank']==3:
        for _ in range(roots):
            v,R=fl.rand_root(F); out['crit3'][fl.crit3(F,v,R)]+=1
    out['crit3']=dict(out['crit3']); return out
if __name__=='__main__':
    seed,n,N=map(int,sys.argv[1:4]); mode=sys.argv[4]; random.seed(seed)
    base={12:None,20:None,28:fl.paley2(13)}
    agg=Counter(); ex=[]
    k=0
    while k<N:
        B=random.choice(fl.pc.bases[n]) if n in fl.pc.bases else base[n]
        H=fl.pc.rand_equiv(B); sig=fl.pc.rand_sig(n)
        fl.setp(BIG)
        if not fl.pc.regular(H,sig): continue
        k+=1; C=fl.signed_perm(n) if mode=='aligned' else np.eye(n,dtype=np.int64)
        o=analyze(H,sig,C)
        agg['min_rank=%d'%o['min_rank']]+=1; agg['grad_rank=%d'%o['grad_rank']]+=1
        agg['FD_q_scalar']+=o['FD_q_scalar']; agg['FA_q_scalar']+=o['FA_q_scalar']; agg['q_u_coupled']+=o['q_u_coupled']
        agg['b_fail_frames']+=o['b_fail_points']>0
        for c,v in o['crit3'].items(): agg['crit3 '+c]+=v
        if o['min_rank']<=7 or o['b_fail_points'] or 'ok' not in o['crit3']: ex.append(o)
    print(json.dumps(dict(seed=seed,n=n,N=N,mode=mode,small_p=SMALL,tally=dict(sorted(agg.items())),exceptions=[{k:(v if not isinstance(v,Counter) else dict(v)) for k,v in e.items()} for e in ex[:5]]),default=str),flush=True)
