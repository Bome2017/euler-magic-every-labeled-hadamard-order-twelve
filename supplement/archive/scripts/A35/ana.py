import exq, json, sys, sympy as sp, time
def analyse(x):
    F=exq.forms_Q(exq.labeled(x['s'],x['Pm']),exq.SIGS[x['s']],x['C'])
    Tb=exq.tangent(F); R=exq.restricted(F,Tb); out=dict(row=x['row'],comp=exq.compressed(R))
    Kb=exq.net(R)
    for k in (3,5):
        g=exq.proj_minor_gcd(Kb,k); out['gcd%d'%k]=str(sp.factor(g.as_expr())) if g is not None else 'all zero'
    out['generic_restricted_rank']=sp.Matrix(Kb.subs({exq.a:3,exq.b:-7,exq.c:11})).rank()
    return out,F,Tb,R
if __name__=='__main__':
    for fn in sys.argv[1:]:
        L=[json.loads(l) for l in open(fn)][1:]
        for x in L:
            if x['direct']==0:
                t0=time.time(); o,*_=analyse(x); o['seedfile']=fn; o['secs']=round(time.time()-t0,1); print(json.dumps(o),flush=True)
