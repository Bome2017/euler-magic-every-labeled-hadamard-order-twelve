# Exact check of Theorem 6.1 (a)-(e) of the manuscript at the recovered frame (row 73,493 of the frozen exception
# list, sigma index 2). Everything is computed over Q with SymPy from the integer inputs in ../inputs; the script
# prints one line per claim and exits nonzero on any failure. Part (f) is the written argument; witness.py checks
# its hypotheses at one probe.
import os, sys, json, hashlib
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','lib'))
import sympy as sp, hadfam as hf
IN=hf.INPUTS
def sha(p): return hashlib.sha256(open(p,'rb').read()).hexdigest()
ok=True
def claim(name,cond):
    global ok; print(('PASS ' if cond else 'FAIL ')+name); ok=ok and bool(cond)
H,sigs=hf.load_inputs()
row=json.load(open(os.path.join(IN,'row73493.json')))
claim('row file is row 73493, sigma index 2', row['row']==73493 and row['s']==2)
pi=row['Pm']; sig=sigs[row['s']]
claim('pi = (0,7,4,2,9,3,5,1,11,8,10,6)', pi==[0,7,4,2,9,3,5,1,11,8,10,6])
claim('sigma = (0 1)(2 3)(4 5)(6 7)(8 11)(9 10)', sig==[1,0,3,2,5,4,7,6,11,10,9,8])
Cint=[[hf.lift(x) for x in r] for r in row['C']]
cols=[]
for j in range(12):
    i=[k for k in range(12) if Cint[k][j]][0]; cols.append(Cint[i][j]*(i+1))
claim('C columns -e1,e2,e3,-e4,-e10,e12,e9,-e11,-e6,-e8,e5,e7', cols==[-1,2,3,-4,-10,12,9,-11,-6,-8,5,7])
X=hf.labeled(H,pi); Xm=sp.Matrix(X)
claim('X X^T = 12 I', Xm*Xm.T==12*sp.eye(12))
G,FD,FA=hf.forms_Q(X,sig,row['C'])
D=FD+8*G; A=FA+8*G
claim('G = F0 = diag(I4,-I8)', G==sp.diag(*([1]*4+[-1]*8)))
for nm,M in (('D',D),('A',A)):
    claim(f'quaternion and cross blocks of {nm} vanish', M[:4,:].is_zero_matrix and M[:,:4].is_zero_matrix)
E=sp.Matrix([1,0,0,0,1,0,0,0,0,0,0,0])
q=sp.symbols('q0:4'); u=sp.symbols('u0:8'); x=sp.Matrix(list(q)+list(u))
lin=lambda M: sp.expand((M*E).T*x)[0,0]
claim('polar row of G is q0 - u0', sp.expand(lin(G)-(q[0]-u[0]))==0)
claim('polar row of D is 4(u1 - u2 + u3)', sp.expand(lin(D)-4*(u[1]-u[2]+u[3]))==0)
claim('polar row of A is -4 u3', sp.expand(lin(A)+4*u[3])==0)
Tb=hf.tangent_Q([G,D,A]); claim('dim T = 9 (F1 holds)', Tb.cols==9)
b,c,w=sp.symbols('b c w')
K=b*D+c*A; Kq=sp.expand((x.T*K*x)[0,0])
L=sp.Matrix([[b,b-c,0],[0,c,-b],[-c,0,c-b]])
pv=sp.Matrix([u[0],u[1]+u[2],u[5]]); rv=sp.Matrix([u[1]-u[2],u[3],u[6]])
claim('K/8 = (u0,u1+u2,u5) L (u1-u2,u3,u6)^T', sp.expand(Kq/8-(pv.T*L*rv)[0,0])==0)
claim('det L = 0', sp.expand(L.det())==0)
m2=[sp.expand(L.extract(r,cc).det()) for r in ([0,1],[0,2],[1,2]) for cc in ([0,1],[0,2],[1,2])]
claim('2x2 minors of L include -b^2 and c^2 (so rank L = 2 off b=c=0)', any(sp.expand(t+b**2)==0 for t in m2) and any(sp.expand(t-c**2)==0 for t in m2))
claim('rank K = 4 over Q(b,c)', K.rank(simplify=True)==4)
for bc in ((1,0),(0,1),(1,1),(1,-1),(2,3),(-5,7)):
    claim(f'rank K = 4 at (b,c)={bc}', K.subs({b:bc[0],c:bc[1]}).rank()==4)
sub={u[0]:q[0],u[2]:u[1],u[3]:0}
claim('on T, K/8 = u6(-2b u1 + (c-b) u5)', sp.expand(Kq.subs(sub)/8-u[6]*(-2*b*u[1]+(c-b)*u[5]))==0)
RG,RD,RA=[Tb.T*M*Tb for M in (G,D,A)]
claim('restricted rank of K is 2 over Q(b,c)', (b*RD+c*RA).rank(simplify=True)==2)
sv=lambda M: [M[i,j] for i in range(M.rows) for j in range(i,M.cols)]
claim('restrictions of G, D, A independent (not compressed)', sp.Matrix([sv(RG),sv(RD),sv(RA)]).rank()==3)
Ku=K[4:,4:]
cp=sp.factor(sp.expand((w*sp.eye(8)-Ku/4).det()))
claim('det(wI8 - Ku/4) = w^4 (w^2-3b^2+2bc-3c^2)^2', sp.expand(cp-w**4*(w**2-3*b**2+2*b*c-3*c**2)**2)==0)
claim('nonzero eigenvalues of Ku have multiplicity 2 (so Ku - a I8 has nullity <= 2 for a != 0)',
      sp.gcd(sp.Poly(w**2-3*b**2+2*b*c-3*c**2,w), sp.Poly(sp.diff(w**2-3*b**2+2*b*c-3*c**2,w),w)).degree()==0)
print('frame data sha256:', sha(os.path.join(IN,'unresolved.json')))
print('ALL PASS' if ok else 'SOME CHECKS FAILED'); sys.exit(0 if ok else 1)
