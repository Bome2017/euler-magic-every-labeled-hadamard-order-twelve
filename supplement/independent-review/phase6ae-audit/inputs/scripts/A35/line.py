import exq, json, sys, sympy as sp, ana
x=[json.loads(l) for l in open(sys.argv[1])][1:]; x=[y for y in x if y['direct']==0][0]
o,F,Tb,R=ana.analyse(x)
a,b,c=exq.a,exq.b,exq.c
Kb=exq.net(R); Kf=exq.net(F)
print('restricted rank on a=8(b+c):',exq.rank_on_line(Kb,(8,1,0),(8,0,1)),' full rank:',exq.rank_on_line(Kf,(8,1,0),(8,0,1)))
for pt in [(8,1,0),(8,0,1),(16,1,1),(0,1,-1)]:
    s={a:pt[0],b:pt[1],c:pt[2]}; print(pt,'rank Kbar',Kb.subs(s).rank(),'rank K',Kf.subs(s).rank())
# quaternion / octonion parts at a=8(b+c)
s={a:8*(3+5),b:3,c:5}; K=Kf.subs(s); print('Kq rank',K[:4,:4].rank(),'Ku rank',K[4:,4:].rank(),'offdiag zero',K[:4,4:].is_zero_matrix)
