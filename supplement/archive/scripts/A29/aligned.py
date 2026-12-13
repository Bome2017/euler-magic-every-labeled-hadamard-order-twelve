# Remark check: at coordinate-aligned conjugators (signed permutations) the three forms are block diagonal between q and u,
# so det = det(top 4x4) * det(bottom 8x8) and the partials vanish where both factors vanish (Bezout): the rank-11 certificate
# must fail. Confirms Macaulay rank < 528 at random signed-permutation C for random regular labelings (orders 12 and 20).
import importlib.util, sys, random, numpy as np, json
spec=importlib.util.spec_from_file_location('pc','/home/user/tc/A29/work/pencil.py'); pc=importlib.util.module_from_spec(spec)
sys.argv=['x','5']; spec.loader.exec_module(pc)
random.seed(5); out=[]
for n in (12,20):
    for t in range(6):
        while True:
            H=pc.rand_equiv(random.choice(pc.bases[n])); sig=pc.rand_sig(n)
            if pc.regular(H,sig): break
        P=list(range(n)); random.shuffle(P); C=np.zeros((n,n),dtype=np.int64)
        for i in range(n): C[P[i],i]=random.choice((1,pc.p-1))
        rk,terms=pc.pencil_test(np.array(H,dtype=np.int64),sig,C)
        out.append(dict(n=n,macaulay_rank=rk,full=rk==528)); print(json.dumps(out[-1]),flush=True)
print('SUMMARY aligned tests',len(out),'full',sum(o['full'] for o in out))
