# Identity-frame structure for labelings where the exhaustive run needed another frame.
import sys,glob,random,json,numpy as np
sys.path.insert(0,'.'); import flag as fl, netstruct as ns
from collections import Counter
D='/home/user/tc/A30/ex12/'
Hf=list(map(int,open(D+'h12.txt').read().split())); H=[Hf[i*12:(i+1)*12] for i in range(12)]
sigs=[list(map(int,l.split())) for l in open(D+'sig.txt') if l.strip()]
random.seed(int(sys.argv[1])); N=int(sys.argv[2])
lines=[]
for f in sorted(glob.glob(D+'fallback_*')):
    si=int(f.split('_s')[1].split('_')[0])
    for l in open(f):
        if l.count('|')>=6: lines.append((si,l))
sample=random.sample(lines,N)
agg=Counter(); ex=[]
for si,l in sample:
    Pm=list(map(int,l.split('|')[0].split())); X=[[H[i][Pm[j]] for j in range(12)] for i in range(12)]
    o=ns.analyze(X,sigs[si],np.eye(12,dtype=np.int64),roots=6)
    key='grad=%d min_rank=%d crit3=%s'%(o['grad_rank'],o['min_rank'],','.join(sorted(o['crit3'])) or '-')
    agg[key]+=1; agg['b_fail_frames']+=o['b_fail_points']>0
    if len(ex)<4 and o['grad_rank']==3 and 'ok' not in o['crit3']: ex.append(dict(si=si,Pm=Pm,**{k:v for k,v in o.items()}))
print(json.dumps(dict(fallback_lines=len(lines),sampled=N,tally=dict(sorted(agg.items())),examples=ex),default=str))
