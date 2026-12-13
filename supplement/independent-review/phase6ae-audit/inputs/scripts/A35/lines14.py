# Exact classification of the rank<=2 restricted lines in the frames of a hunt2C replay file whose R2 test failed.
import sys,json,random; sys.path.insert(0,'/home/user/tc/A35'); import exq, ana, thmC as tc, numpy as np, sympy as sp
random.seed(5); fl=tc.fl; fl.setp(tc.P)
L=[json.loads(l) for l in open(sys.argv[1])][1:]
for x in L:
    X=exq.labeled(x['s'],x['Pm']); F,_=fl.forms(X,exq.SIGS[x['s']],np.array(x['C'],dtype=np.int64)%tc.P)
    if tc.R2fin(tc.tb.restricted(F)): continue
    o,FQ,Tb,R=ana.analyse(x); Kb=exq.net(R); Kf=exq.net(FQ)
    g=sp.Poly(sp.factor(sp.sympify(o['gcd3'])).as_expr() if o['gcd3']!='all zero' else 0,exq.a,exq.b,exq.c)
    rec=dict(row=x['row'],s=x['s'],direct=x['direct'],gcd3=o['gcd3'])
    if g.total_degree()==1:
        co=[g.coeff_monomial(m) for m in (exq.a,exq.b,exq.c)]
        ns=sp.Matrix([co]).nullspace(); p0,p1=[list(v) for v in ns]
        rec['restricted_rank_on_line']=exq.rank_on_line(Kb,p0,p1); rec['full_rank_on_line']=exq.rank_on_line(Kf,p0,p1)
        s={exq.a:p0[0]+3*p1[0],exq.b:p0[1]+3*p1[1],exq.c:p0[2]+3*p1[2]}; K=Kf.subs(s)
        rec['Kq_rank']=K[:4,:4].rank(); rec['Ku_rank']=K[4:,4:].rank(); rec['offdiag0']=K[:4,4:].is_zero_matrix
        rec['WD_WA']=[str(sp.Matrix(M[:4,:4]).applyfunc(int).tolist()) for M in FQ[1:]]
    print(json.dumps(rec),flush=True)
