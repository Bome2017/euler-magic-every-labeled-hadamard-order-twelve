# San's singular-case remark: quadrics x^T M_i x with common zero P and dependent differentials at P (sum t_i M_i P = 0).
# Then every partial of det(sum t_i M_i) vanishes at that t: for rank 11, adj(M) = c P P^T and d det/dt_i = c P^T M_i P = 0;
# below rank 11, adj(M) = 0. Exact check on random integer 12x12 pencils (sympy).
import sympy as sp, random
random.seed(11); n=12; res=[]
for trial in range(3):
    P=sp.Matrix([random.randint(-3,3) for _ in range(n)]);
    while P[0]==0: P[0]=random.randint(1,3)
    # basis of P^perp, then M0 = B S B^T with S random symmetric 11x11: M0 P = 0, rank 11 generically
    B=sp.Matrix.hstack(*P.T.nullspace()); S=sp.Matrix(n-1,n-1,lambda i,j:0)
    for i in range(n-1):
        for j in range(i,n-1): S[i,j]=S[j,i]=random.randint(-4,4)
    M0=B*S*B.T
    Ms=[M0]
    for k in range(3):
        A=sp.Matrix(n,n,lambda i,j:0)
        for i in range(n):
            for j in range(i,n): A[i,j]=A[j,i]=random.randint(-4,4)
        # force P^T A P = 0 by adjusting with e0 e0^T
        A=A-((P.T*A*P)[0]/P[0]**2)*sp.Matrix(n,n,lambda i,j:1 if i==j==0 else 0)
        Ms.append(A)
    t=sp.symbols('t0:4'); Mt=sum((ti*Mi for ti,Mi in zip(t,Ms)),sp.zeros(n,n))
    adj=M0.adjugate(); rk=M0.rank()
    c=adj[0,0]/(P[0]*P[0])
    prop=(adj==c*P*P.T)
    grads=[(adj*Mi).trace() for Mi in Ms]
    res.append((rk,prop,grads,[ (P.T*Mi*P)[0] for Mi in Ms]))
for r in res: print('rank M0 =',r[0],'; adj(M0) proportional to P P^T:',r[1],'; partials of det at t=(1,0,0,0):',r[2],'; P^T M_i P:',r[3])
