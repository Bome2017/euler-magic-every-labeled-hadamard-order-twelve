# Theorem C on (i) the frozen order-12 identity exceptions with independent gradients, (ii) Codex's five scalar
# fixtures, (iii) every non-compressed frame without a simple-spectrum member in a hunt2C replay file.
import sys,json,random; sys.path.insert(0,'/home/user/tc/A35'); import thmC as tc, numpy as np
from collections import Counter
random.seed(int(sys.argv[2])); fl=tc.fl; fl.setp(tc.P); c2=tc.c2; tb=tc.tb
D='/home/user/tc/A30/ex12/'; Hf=list(map(int,open(D+'h12.txt').read().split())); H=[Hf[i*12:(i+1)*12] for i in range(12)]
sigs=[list(map(int,l.split())) for l in open(D+'sig.txt') if l.strip()]
mode=sys.argv[1]; t=Counter(); I=np.eye(12,dtype=np.int64)
def rec(tag,F,direct=None):
    o=tc.thmC(F)
    if not o['g3']: t[tag+' g3 false']+=1; return
    if direct is None: direct=c2.direct(F,10)
    key='%s comp=%s R2fin=%s direct=%s'%(tag,o['comp'],o['R2fin'],direct>0); t[key]+=1
    if o['applies'] and direct==0: t['CONTRADICTION']+=1
if mode=='ident':
    for line in open(sys.argv[3]):
        a=list(map(int,line.split())); s,Pm=a[0],a[1:]
        X=[[H[i][Pm[j]] for j in range(12)] for i in range(12)]; F,_=fl.forms(X,sigs[s],I)
        if fl.rank(c2.gradients(F))<3: t['ident g3 false']+=1; continue
        if tb.restricted and fl.rank([fl.sym_vec(x) for x in tb.restricted(F)])<3: t['ident compressed (C never applies)']+=1; continue
        rec('ident',F,direct=c2.direct(F,3))
elif mode=='scalar':
    for fx in json.load(open('/home/user/tc/A34/codex/scalar_inputs.json')):
        C=np.array(fx['C'],dtype=np.int64)%tc.P; F,_=fl.forms(fx['H'],fx['sig'],C); rec('scalar',F,direct=c2.direct(F,20))
elif mode=='replay':
    L=[json.loads(l) for l in open(sys.argv[3])][1:]
    for x in L:
        X=[[H[i][x['Pm'][j]] for j in range(12)] for i in range(12)]
        F,_=fl.forms(X,sigs[x['s']],np.array(x['C'],dtype=np.int64)%tc.P)
        rec('replay(B=%s)'%x['o']['Bfin'],F,direct=x['direct'])
print(json.dumps(dict(tally=dict(sorted(t.items())))))
