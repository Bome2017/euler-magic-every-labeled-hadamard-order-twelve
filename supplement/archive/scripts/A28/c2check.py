# Independent check of Codex's identity c2 = -(o.o)^2 h, with C(o+mu D) = mu^2 (c2 + mu c3), c2 = D^T M D,
# M the half-Hessian of note 29, h = det M, on random integer data (exact, sympy).
import sympy as sp, random
x=sp.symbols('x0:3'); mu=sp.Symbol('mu'); random.seed(5); ok=0
for t in range(200):
    d=sp.Matrix([random.randint(-6,6) for _ in range(3)]); a=sp.Matrix([random.randint(-6,6) for _ in range(3)])
    S=lambda: (lambda B: B+B.T)(sp.Matrix(3,3,lambda i,j: random.randint(-5,5)))
    QD,QA=S(),S(); X=sp.Matrix(x)
    C=(a.dot(X))*(X.T*QD*X)[0]-(d.dot(X))*(X.T*QA*X)[0]
    o=d.cross(a)
    if o==sp.zeros(3,1): continue
    u=(o.T*QD*o)[0]; v=(o.T*QA*o)[0]; g=u*a-v*d; D=g.cross(o); r=o.dot(o)
    M=a*(QD*o).T+(QD*o)*a.T-d*(QA*o).T-(QA*o)*d.T; h=M.det()
    Hs=sp.hessian(C,x).subs(dict(zip(x,o)))
    assert Hs==2*M and M*o==g and sp.Matrix([sp.diff(C,xi) for xi in x]).subs(dict(zip(x,o)))==g
    P=sp.Poly(sp.expand(C.subs(dict(zip(x,o+mu*D)))),mu)
    cs=[P.coeff_monomial(mu**k) for k in range(4)]
    assert cs[0]==0 and cs[1]==0 and cs[2]==(D.T*M*D)[0]==-r**2*h and cs[3]==C.subs(dict(zip(x,D)))
    ok+=1
print('c2 = D^T M D = -(o.o)^2 h, Hessian = 2M, grad C(o) = M o = g, C(o)=grad.D=0, c3 = C(D): all exact on %d random cases'%ok)
