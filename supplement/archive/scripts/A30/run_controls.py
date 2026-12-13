import sys,json,random,numpy as np,time
sys.path.insert(0,'.'); import flag as fl
cert=json.load(open('/home/user/tc/A29/src/Math_Transfer_Certificates/mixed_certificates.json'))
random.seed(int(sys.argv[1]) if len(sys.argv)>1 else 7)
for prm in (101,):
    fl.setp(prm)
    for c in cert:
        H,sig,n=c['H'],c['sigma'],c['n']
        res={'tag':c['tag'],'p':prm}
        for kind in ('aligned','random'):
            for comp in (1,-1):
                ok=0; tries=0; fails={}
                for f in range(40):
                    C=fl.signed_perm(n) if kind=='aligned' else fl.rand_orth(n)
                    if (fl.pc.detp(C)==1)!=(comp==1):
                        R=np.eye(n,dtype=np.int64); R[0,0]=prm-1; C=C@R%prm
                    F,_=fl.forms(H,sig,C); o,t,st=fl.flag_test(F)
                    ok+=o; tries+=t
                    for s in st:
                        if s!='ok': fails[s]=fails.get(s,0)+1
                res[f'{kind}{"+" if comp==1 else "-"}']=f'{ok}/40 (attempts {tries}, failed stages {fails})'
        print(json.dumps(res),flush=True)
