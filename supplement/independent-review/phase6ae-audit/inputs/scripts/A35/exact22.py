# Exact gcds of projected 3x3 and 5x5 restricted minors for every non-compressed frame of a hunt2C replay file whose
# modular Theorem B certificate failed: separates a failed finiteness test from genuine positive-dimensionality.
import sys,json; sys.path.insert(0,'/home/user/tc/A35'); import ana
for l in list(open(sys.argv[1]))[1:]:
    x=json.loads(l)
    if x['o']['Bfin']: continue
    o,*_=ana.analyse(x); o['direct']=x['direct']; print(json.dumps(o),flush=True)
