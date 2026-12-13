# Fast modular version of deduce.py parts (2)-(3) for the order-20 controls (and order 12 for cross-check).
# C mod p is the reduction of a rational orthogonal matrix (product of reflections I-2vv^T/v^Tv, v integral, v^Tv a unit mod p),
# so a nonzero 3x3 minor mod p of [<U_b,F_D>;<U_b,F_A>;<U_b,phi_c-phi_c'>] certifies rank 3 over Q for that rational C.
import importlib.util, sys, random, numpy as np, json, itertools
spec=importlib.util.spec_from_file_location('pc','/home/user/tc/A29/work/pencil.py'); pc=importlib.util.module_from_spec(spec)
sys.argv=['x','7','1000003']; spec.loader.exec_module(pc); p=pc.p
random.seed(7)
cert=json.load(open('/home/user/tc/A29/src/Math_Transfer_Certificates/mixed_certificates.json'))
trip=list(itertools.combinations(range(7),3)); out=[]
for rec in cert:
    H=np.array(rec['H'],dtype=np.int64); sig=rec['sigma']; n=len(H); tag=rec['tag']
    MD=H*np.diag(H)[None,:]; MA=H[:,sig]*np.array([H[j,sig[j]] for j in range(n)])[None,:]
    FD=MD.T-MD; FA=MA.T-MA; I,J=np.triu_indices(n,1); fD=FD[I,J]%p; fA=FA[I,J]%p
    Phi=np.zeros((n*n,len(I)),dtype=np.int64)
    for a in range(n):
        for u in range(n): Phi[a*n+u]=(np.where(I==a,H[a,u]*H[J,u],0)-np.where(J==a,H[a,u]*H[I,u],0))%p
    a_,b_=np.triu_indices(n*n,1)
    for comp in (0,1):
        for trial in range(3):
            C=pc.rand_orth(n)
            if (pc.detp(C)==1)!=(comp==0):
                C2=np.eye(n,dtype=np.int64); v=np.array([random.randint(1,5) for _ in range(n)]); nv=int(v@v)%p
                C=pc.mmp(C,(np.eye(n,dtype=np.int64)-2*pow(nv,-1,p)*np.outer(v,v))%p)   # extra generic reflection, not the quaternion one
            dt=pc.detp(C); assert dt==(1 if comp==0 else p-1)
            Ue=[]
            for b in range(1,8):
                B=np.zeros((n,n),dtype=np.int64)
                for s in range(4,n,8): B[s:s+8,s:s+8]=pc.L8[b]
                U=pc.mmp(pc.mmp(C,B),C.T); Ue.append(U[I,J])
            Ue=np.array(Ue)            # 7 x edges
            lD=(Ue@fD)%p; lA=(Ue@fA)%p
            r2=any((int(lD[x])*int(lA[y])-int(lD[y])*int(lA[x]))%p for x,y in itertools.combinations(range(7),2))
            PU=(Phi@Ue.T)%p             # cells x 7
            unsep=0
            CH=2000000
            for s in range(0,len(a_),CH):
                LB=(PU[a_[s:s+CH]]-PU[b_[s:s+CH]])%p
                ok=np.zeros(len(LB),dtype=bool)
                for (x,y,z) in trip:
                    cr=[(int(lD[y])*int(lA[z])-int(lD[z])*int(lA[y]))%p,(int(lD[z])*int(lA[x])-int(lD[x])*int(lA[z]))%p,(int(lD[x])*int(lA[y])-int(lD[y])*int(lA[x]))%p]
                    d=(LB[:,x]*cr[0]%p+LB[:,y]*cr[1]%p+LB[:,z]*cr[2]%p)%p
                    ok|=(d!=0)
                unsep+=int((~ok).sum())
            out.append(dict(tag=tag,n=n,det=('+1' if comp==0 else '-1'),trial=trial,restricted_gradient_rank2=bool(r2),cell_pairs=len(a_),unseparated_pairs_on_7_octonion_dirs=unsep))
            print(json.dumps(out[-1]),flush=True)
json.dump(out,open('deduce_p_result.json','w'),indent=1)
print('SUMMARY tests',len(out),'all pass',all(o['restricted_gradient_rank2'] and o['unseparated_pairs_on_7_octonion_dirs']==0 for o in out))
