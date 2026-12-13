# Exact restricted-net lines of the 16 non-compressed order-12 identity exceptions (frozen list).
import sys,json; sys.path.insert(0,'/home/user/tc/A35'); import exq, ana, thmC as tc, numpy as np, sympy as sp
fl=tc.fl; fl.setp(tc.P); c2=tc.c2; I=np.eye(12,dtype=np.int64); n=0
for li,line in enumerate(open('/home/user/tc/A32/codex/exceptions.txt')):
    v=list(map(int,line.split())); s,Pm=v[0],v[1:]
    F,_=fl.forms(exq.labeled(s,Pm),exq.SIGS[s],I)
    if fl.rank(c2.gradients(F))<3 or fl.rank([fl.sym_vec(x) for x in tc.tb.restricted(F)])<3: continue
    x=dict(row=li,s=s,Pm=Pm,C=I.tolist()); o,FQ,Tb,R=ana.analyse(x); Kb=exq.net(R); Kf=exq.net(FQ)
    rec=dict(row=li,s=s,comp=o['comp'],gcd3=o['gcd3'])
    if o['gcd3']=='a - 8*b - 8*c':
        rec['restricted_rank_on_line']=exq.rank_on_line(Kb,(8,1,0),(8,0,1)); rec['full_rank_on_line']=exq.rank_on_line(Kf,(8,1,0),(8,0,1))
        rec['Kq_zero_on_line']=all(Kf.subs({exq.a:8*(p+q),exq.b:p,exq.c:q})[:4,:].is_zero_matrix for p,q in ((1,0),(0,1)))
    print(json.dumps(rec),flush=True); n+=1
print('count',n)
