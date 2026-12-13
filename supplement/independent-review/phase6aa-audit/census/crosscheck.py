"""Ports the actual C++ root choices to the original full-matrix Python criterion.
Only the archived order-12 jobs are used. Links the fixed representatives, sign
transport, ambient Gram, aligned blocks, restricted root shortcut and full test."""
from pathlib import Path
import os,sys,tempfile,subprocess,json,collections
import numpy as np
if not __debug__:raise SystemExit('enable assertions')
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'certificates'))
import check as cert
sys.path.insert(0,str(here))
from summary import read_exceptions
src=cert.src/'scripts'
H=np.loadtxt(src/'A28/h12.txt',dtype=np.int64).reshape(12,12)
S=np.loadtxt(src/'A28/sig.txt',dtype=np.int64)
P=8191
cases=[]
id=list(range(12))
def append(i,pm,pi,sign,m):
    cases.append([i,m,*pm,*pi,*sign])
sample=cert.load_sample()
for i,j in cert.jobs:
    for fb in (0,1):
        for line in sample[cert.name(i,j,fb)].splitlines(keepends=True)[:3]:
            _,raw=cert.parse(line,i,j,fb)
            pm,pi,sign=raw[3:15],raw[15:27],raw[27:39]
            append(i,pm,pi,sign,12)
            for d in [1,-1]:append(i,pm,id,[d]+[1]*11,8 if not fb else 12)
# Include every rank-three identity obstruction and deterministic rank-one/two controls.
sys.path.insert(0,str(here.parent/'controls'))
import obstruction as ob
for idx,row in enumerate(read_exceptions().splitlines()):
    i,*pm=map(int,row.split())
    d=ob.polar(sum(r[k] for r,k in zip(ob.lookup,pm)))
    a=ob.polar(sum(r[pm[j]] for r,j in zip(ob.lookup,S[i].tolist())))
    if idx%10000==0 or len(ob.rank_basis([d,a]))==2:append(i,pm,id,[1]*12,12)
driver=r'''
template<int k> void report(const O& o,const Q& q){
    Test<k> t;
    Elim<k> g;
    bool ok=t.setup(o,q,g);
    array<int,k> x{};
    int status=1;
    if(ok){
        Stream rng{UINT64_C(0xce72baaf414a0f09)};
        for(int j=0;j<k-3;++j)x[g.freecol[j]]=rng.next()%p;
        g.solve(x,3);
        status=t.attempt(g,UINT64_C(0xce72baaf414a0f09));
    }
    cout<<status;
    for(int i=0;i<12;++i)cout<<" "<<((i+8)%12<k?x[(i+8)%12]:0);
    for(auto &h:t.M)for(auto &a:h)for(int y:a)cout<<" "<<y;
    cout<<"\n";
}
int main(int,char**argv){
    int s,m,prev=-1;
    while(std::cin>>s>>m){
        if(s!=prev){init(argv[1],argv[2],s);prepare();prev=s;}
        W pm,pi,sign;
        for(auto *v:{&pm,&pi,&sign})for(auto &x:*v)require(bool(std::cin>>x));
        O o=block<8>(pm,pi,sign);
        Q q=block<4>(pm,pi,sign);
        require(regular(pm,0));
        if(m==8){require(tail(pm)==o);report<8>(o,q);}
        else report<12>(o,q);
    }
}
'''
with tempfile.TemporaryDirectory() as wd:
    d=Path(wd)
    file=(here/'independent.cpp').read_text().split('int main(')[0]
    assert 'static void init(' in file
    (d/'cross.cpp').write_text(file.replace('static void init(const char* hf,const char* sf,int si){',
      'static void init(const char* hf,const char* sf,int si){ for(auto &r:sgn)for(int &x:r)x=0;')+driver)
    subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O2','-fsanitize=undefined','-fno-sanitize-recover=all',d/'cross.cpp','-o',d/'cross'],check=True)
    out=subprocess.check_output([d/'cross',src/'A28/h12.txt',src/'A28/sig.txt'],
        input=''.join(' '.join(map(str,row))+'\n' for row in cases),text=True)
    (d/'flag.py').write_text((src/'A30/flag.py').read_text().replace('/home/user/tc/A29/work/pencil.py',str(src/'A29/pencil.py')))
    sys.path.insert(0,wd)
    import flag as fl
fl.setp(P)
tab=collections.Counter()
transports=0
for t,(case,line) in enumerate(zip(cases,out.splitlines(),strict=True)):
    i,m=case[:2];pm,pi,s=case[2:14],case[14:26],case[26:38]
    y=np.array(list(map(int,line.split())),dtype=np.int64)
    state=int(y[0]);v=y[1:13];M=y[13:].reshape(2,m,m)
    C=np.zeros((12,12),dtype=np.int64)
    C[pi,id]=s
    X=H[:,pm]
    F,A=fl.forms(X,S[i],C)
    idx=([*range(4,12),*range(4)])[:m]
    assert np.array_equal(M%P,np.array(F[1:])[:,idx][:,:,idx])
    assert all(fl.q(a,fl.E)==0 for a in F)
    assert all(fl.b(a,fl.E,v)==0 for a in F)
    rank=fl.rank([(a@fl.E%P)[idx] for a in F])
    if state==1:assert rank<3
    else:
        assert rank==3
        if m==12 or state==0:
            r=fl.crit3(F,v,np.eye(3,dtype=np.int64))
            assert r==['ok','gradient','G(v)','rankT1','G_P|S=0','H1,H2 dependent on S'][state],(state,r)
    tab[m,state]+=1
    if t%31==0:
        perm=np.roll(np.array(id),1+t%11)
        inv=np.argsort(perm)
        R=np.eye(12,dtype=np.int64)[perm,:]
        D1=np.diag([(-1)**((t+7*j)%5) for j in id])
        D2=np.diag([(-1)**((3*t+11*j)%7) for j in id])
        Y=R@D1@X@D2@R.T
        sig=inv[S[i,perm]]
        F2,A2=fl.forms(Y,sig,R@D1@C)
        assert all(np.array_equal(a,b) for a,b in zip(F,F2))
        assert all(np.array_equal((R@D1@a@D2@R.T)%P,b) for a,b in zip(A,A2))
        transports+=1
assert tab[12,3] and tab[12,4] and tab[12,5] and tab[8,0] and tab[12,0]
print('PASS',len(cases),'matrix and tangent comparisons; dimension/stage totals',sorted(tab.items()))
print('PASS',transports,'signed simultaneous transports including twelve coefficient matrices each')
