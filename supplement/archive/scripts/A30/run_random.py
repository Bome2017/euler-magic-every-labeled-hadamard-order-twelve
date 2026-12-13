# random labelings: H a random equivalent of a base Hadamard matrix, sigma a random fixed-point-free involution
import sys,json,random,numpy as np,time
sys.path.insert(0,'.'); import flag as fl
seed,n,N,want=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),sys.argv[4]   # want: regular|singular
random.seed(seed); fl.setp(101)
def base(n):
    if n in fl.pc.bases: return random.choice(fl.pc.bases[n])
    H={28:fl.paley2(13),36:fl.paley2(17),44:fl.pc.paley1(43)}[n]; assert fl.is_hadamard(H); return H
tally={}; t0=time.time(); k=0; tried=0
while k<N:
    H=fl.pc.rand_equiv(base(n)); sig=fl.pc.rand_sig(n); tried+=1
    reg=fl.pc.regular(H,sig)
    if (want=='regular')!=reg: 
        if tried>200*N: break
        continue
    k+=1
    for kind in ('aligned','random'):
        for comp in (1,-1):
            C=fl.signed_perm(n) if kind=='aligned' else fl.rand_orth(n)
            if (fl.pc.detp(C)==1)!=(comp==1):
                R=np.eye(n,dtype=np.int64); R[0,0]=100; C=C@R%101
            F,_=fl.forms(H,sig,C); o,t,st=fl.flag_test(F)
            key=f'{kind}{"+" if comp==1 else "-"}'
            d=tally.setdefault(key,{'pass':0,'fail':0,'lastfail':None})
            if o: d['pass']+=1
            else: d['fail']+=1; d['lastfail']=dict(H=H,sig=sig,stages=st)
print(json.dumps(dict(seed=seed,n=n,want=want,labelings=k,time=round(time.time()-t0,1),tally={a:{x:y for x,y in b.items() if x!='lastfail'} for a,b in tally.items()})),flush=True)
for a,b_ in tally.items():
    if b_['lastfail']: print('FAIL',a,json.dumps(b_['lastfail']),flush=True)
