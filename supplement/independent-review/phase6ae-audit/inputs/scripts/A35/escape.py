# Frame escape for the 16 non-compressed identity-trap labelings (row list from ident16.log): at M random
# block-preserving signed-permutation frames and M random general signed-permutation frames, record whether Theorem C
# (or Theorem 34.1) certifies the frame and whether a direct root succeeds.
import sys,json,random; sys.path.insert(0,'/home/user/tc/A35'); import thmC as tc, numpy as np
from collections import Counter
random.seed(int(sys.argv[1])); M=int(sys.argv[2]); fl=tc.fl; fl.setp(tc.P); c2=tc.c2; P=tc.P; t34=tc.tb.t34
D='/home/user/tc/A30/ex12/'; Hf=list(map(int,open(D+'h12.txt').read().split())); H=[Hf[i*12:(i+1)*12] for i in range(12)]
sigs=[list(map(int,l.split())) for l in open(D+'sig.txt') if l.strip()]
rows=[json.loads(l)['row'] for l in open('ident16.log') if l.startswith('{')]
lines=open('/home/user/tc/A32/codex/exceptions.txt').read().split('\n')
def frame(block):
    if block: p=list(range(4)); q=list(range(4,12)); random.shuffle(p); random.shuffle(q); Pm=p+q
    else: Pm=list(range(12)); random.shuffle(Pm)
    C=np.zeros((12,12),dtype=np.int64)
    for i in range(12): C[Pm[i],i]=random.choice((1,P-1))
    return C
per={}; t=Counter()
for r in rows:
    a=list(map(int,lines[r].split())); s,Pm=a[0],a[1:]; X=[[H[i][Pm[j]] for j in range(12)] for i in range(12)]; got=Counter()
    for block in (True,False):
        for _ in range(M):
            F,_=fl.forms(X,sigs[s],frame(block))
            o=tc.thmC(F)
            if not o['g3']: got['g3 false']+=1; continue
            ss=t34.ss_cert(F); d=c2.direct(F,3)>0
            k='%s comp=%s C=%s 34.1=%s direct=%s'%('block' if block else 'general',o['comp'],o['applies'],ss and not o['comp'],d)
            got[k]+=1; t[k]+=1
            if o['applies'] and not d: t['CONTRADICTION']+=1
    per[r]=dict(got)
    print(json.dumps(dict(row=r,s=s,frames=dict(sorted(got.items())))),flush=True)
print(json.dumps(dict(tally=dict(sorted(t.items())))))
