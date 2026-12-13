# Standalone copy of the research script A35/witness.py (paths made relative). Usage: python3 witness.py "$(cat ../inputs/row73493.json)"
# Exact proof data that every root fails at a frame whose restricted net contains the line L = {a = 8(b+c)} with
# K_q == 0 and generic full rank 4 on L (Proposition 36.6). At one rational root v in T we check, over Q:
#   K := the member of L with K(v) = 0; K_q = 0; rank K_u = 4; Ku e4 and Ku v_u independent (so I = <e4, v_u> is a
#   2-dimensional totally isotropic subspace of the nondegenerate quotient R^8 / ker K_u, and I-perp = I).
# These are open conditions in v, so they hold on a dense open set of roots; there (3) fails (or an earlier condition),
# and since success is open (Proposition 33.6) no root succeeds.
import sys,json,random; import os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','lib')); import hadfam as hf, sympy as sp
x=json.loads(sys.argv[1]) if sys.argv[1].startswith('{') else [y for y in [json.loads(l) for l in open(sys.argv[1])][1:] if y['direct']==0][0]
C=x.get('C') or [[int(i==j) for j in range(12)] for i in range(12)]
H,SIGS=hf.load_inputs(); F=hf.forms_Q(hf.labeled(H,x['Pm']),SIGS[x['s']],C); Tb=hf.tangent_Q(F)
rng=random.Random(11); v=Tb*sp.Matrix([rng.randint(-5,5) for _ in range(9)])
q=lambda M,u,w: (u.T*M*w)[0,0]
L0=8*F[0]+F[1]; L1=8*F[0]+F[2]                         # (a,b,c) = (8,1,0), (8,0,1) span L
K=q(L1,v,v)*L0-q(L0,v,v)*L1                            # member of L vanishing at v
e4=sp.Matrix([0]*4+[1]+[0]*7)
Ku=K[4:,4:]; vu=v[4:,0]; E4=sp.Matrix([1]+[0]*7)
res=dict(row=x['row'], Kv_zero=bool(q(K,v,v)==0), Kq_zero=K[:4,:].is_zero_matrix and K[:,:4].is_zero_matrix,
         rank_Ku=int(Ku.rank()), I_dim=int(sp.Matrix.hstack(Ku*E4,Ku*vu).rank()),
         isotropy=[int(q(Ku,E4,E4)),int(q(Ku,E4,vu)),int(q(Ku,vu,vu))], v_in_T=all(bool(q(M,sp.Matrix([1,0,0,0,1]+[0]*7),v)==0) for M in F))
res['proves_generic_failure']=res['Kv_zero'] and res['Kq_zero'] and res['rank_Ku']==4 and res['I_dim']==2 and res['isotropy']==[0,0,0] and res['v_in_T']
print(json.dumps(res,default=str))
