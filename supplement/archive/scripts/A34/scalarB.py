# Codex's five archived scalar-quaternion order-12 frames (X8 contains the line L0). Theorem B, Theorem 34.1, direct.
import sys,random,json; sys.path.insert(0,'/home/user/tc/A34'); import thmB as tb, numpy as np
random.seed(22); fl=tb.fl; fl.setp(tb.P); t34=tb.t34
for i,d in enumerate(json.load(open('/home/user/tc/A34/codex/scalar_inputs.json'))):
    C=np.array(d['C'],dtype=np.int64)%tb.P
    F,_=fl.forms(d['H'],d['sig'],C)
    o=tb.thmB(F); o34=t34.thm34(F); o['thm34']=o34['applies']; o['ss']=o34.get('ss'); o['direct_ok_of_20']=tb.c2.direct(F,20)
    o['fixture']=i; o['codex_F3']=d['has_F3_certificate']; print(json.dumps(o),flush=True)
