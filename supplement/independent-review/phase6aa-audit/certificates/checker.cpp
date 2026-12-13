// Verify given flags by direct polar actions and division-free row tests.
// Input is the normalized stream emitted by check.py. No searches or RNG.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
using namespace std;
using Z=int64_t;
constexpr int n=12;
constexpr Z p=1000003;
using V=array<Z,n>;
using M=array<V,n>;
using Forms=array<V,3>;
using Coeff=array<Z,3>;
using Diags=array<M,2>;
constexpr V base={1,0,0,0,1,0,0,0,0,0,0,0};
constexpr V ident={0,1,2,3,4,5,6,7,8,9,10,11};
constexpr V ones={1,1,1,1,1,1,1,1,1,1,1,1};
void require(bool b,const char *s){if(!b)throw runtime_error(s);}
template<class T> void row(T& a) {for(auto &x:a)require(bool(cin>>x),"short row");}
template<class T> bool reduced(const T& a) {for(auto x:a)if(x<0||x>=p)return false;return true;}
Z mod(Z a){return (a%p+p)%p;}
Z bil(const V& a,const V& b){Z s=0;for(int i=0;i<n;++i)s+=a[i]*b[i];return mod(s);}
V lin(Z a,const V& x,Z b,const V& y){
    V z{};for(int j=0;j<n;++j)z[j]=mod(a*x[j]+b*y[j]);return z;
}
V applyrow(const Coeff& a,const Forms& F){
    V out{};
    for(int j=0;j<n;++j)out[j]=mod(a[0]*F[0][j]+a[1]*F[1][j]+a[2]*F[2][j]);
    return out;
}
int dim(initializer_list<V> rows){
    // Store a row under its leading nonzero column. Never divide.
    M basis{};int r=0;
    for(V x:rows)for(int j=0;j<n;++j)if(x[j]){
        const Z a=basis[j][j],b=x[j];
        if(!a){basis[j]=x;++r;break;}
        for(int k=j+1;k<n;++k)x[k]=mod(a*x[k]-b*basis[j][k]);
    }
    return r;
}
struct Case {
    int i,first,fb;
    V pi,C,s,v,w;
    array<Coeff,3> R;
    array<Z,2> a;
};
int orient(V x){
    int t=1;
    for(int i=0;i<n;++i)for(int j=0;j<i;++j)if(x[j]>x[i])t=-t;
    sort(x.begin(),x.end());
    require(x==ident,"permutation");
    return t;
}
struct Surface {
    M X{};
    V sigma{};
    int sgn[8][8]{};
    Surface(){
        for(int b=0;b<8;++b){sgn[0][b]=sgn[b][0]=1;if(b)sgn[b][b]=-1;}
        for(const string h:{"123","145","176","246","257","347","365"})
            for(int l=0;l<3;++l){
                int a=h[l]-'0',b=h[(l+1)%3]-'0';
                require((a^b)==h[(l+2)%3]-'0',"Fano product");
                sgn[a][b]=1;sgn[b][a]=-1;
            }
        for(const auto &r:sgn)for(auto x:r)require(x==1||x==-1,"Fano sign");
    }
    bool regular() const {
        int a=0,b=0;
        for(int i=0;i<n;++i)for(int j=0;j<i;++j){
            int d=(X[i][j]*X[j][j]-X[j][i]*X[i][i])/2;
            int g=(X[i][sigma[j]]*X[j][sigma[j]]-X[j][sigma[i]]*X[i][sigma[i]])/2;
            if(a*g!=b*d)return true;
            if(d||g){a=d;b=g;}
        }
        return false;
    }
    Diags build(const V& C,const V& s) const {
        // Row number in frame coordinates. C maps a local coordinate to its physical row.
        Diags D{};
        for(int r=0;r<n;++r){
            int off=r<4?0:4,m=off?8:4;
            int i=C[r];
            for(int b=0;b<m;++b){
                int j=(r-off)^b;
                int sign=s[r]*s[off+j]*sgn[b][j];
                D[0][r][off+b]=sign*X[C[off+j]][i];
                D[1][r][off+b]=sign*X[C[off+j]][sigma[i]];
            }
            for(int k=0;k<2;++k)
                require(D[k][r][0]+D[k][r][4]==X[i][k?sigma[i]:i],"base output");
        }
        return D;
    }
};
Forms polar(const Diags& D,const V& x){
    // Apply each form to x, bypassing both form construction and change of basis on matrices.
    Forms A{};
    for(int j=0;j<n;++j) A[0][j]=mod((j<4?1:-1)*x[j]);
    for(int k=0;k<2;++k){
        auto& y=A[k+1];
        for(const auto& row:D[k]){
            Z c=bil(row,x);
            for(int j=0;j<n;++j)y[j]+=row[j]*c;
        }
        for(int j=0;j<n;++j)y[j]=mod(y[j]-(j<4?12*x[j]:0));
    }
    return A;
}
void proof(const Diags& D,const Case& c) {
    const V &v=c.v,&w=c.w;
    const auto &R=c.R;
    Z det=0;
    for(int i=0;i<3;++i){
        int j=(i+1)%3,k=(i+2)%3;
        det+=R[0][i]*mod(R[1][j]*R[2][k]-R[1][k]*R[2][j]);
    }
    require(mod(det)!=0,"singular basis change");
    const auto b=polar(D,base),x=polar(D,v),y=polar(D,w);
    require(dim({b[0],b[1],b[2]})==3,"base rank");
    for(const V& r:b){
        require(!bil(r,base),"base point");
        require(!bil(r,v),"root tangent");
    }
    const V gbase=applyrow(R[0],b);
    const Z g=bil(applyrow(R[0],x),v);
    require(g!=0,"root pivot");
    V he[2],hv[2],hw[2];
    for(int j=0;j<2;++j){
        Z t=bil(applyrow(R[j+1],x),v);
        auto h=[&](const Forms& B){return lin(g,applyrow(R[j+1],B),-t,applyrow(R[0],B));};
        he[j]=h(b);hv[j]=h(x);hw[j]=h(y);
        require(!bil(hv[j],v),"child center");
        require(!bil(he[j],w)&&!bil(hv[j],w),"child tangent");
    }
    require(dim({he[0],he[1],hv[0],hv[1]})==4,"child rank");
    require(bil(gbase,w)!=0,"child transverse");
    const Z a=bil(hw[0],w),t=bil(hw[1],w);
    require(mod(c.a[0]*a+c.a[1]*t)!=0,"child pivot");
    V jv=lin(t,hv[0],-a,hv[1]),jw=lin(t,hw[0],-a,hw[1]);
    V gv=lin(c.a[0],hv[0],c.a[1],hv[1]);
    require(!bil(jw,w),"leaf center");
    require(dim({he[0],he[1],jv})==3,"leaf ambient");
    require(dim({he[0],he[1],jv,jw})==4,"leaf regularity");
    require(dim({he[0],he[1],jv,jw,gv})==5,"leaf transverse");
    require(dim({he[0],he[1],hv[0],hv[1],jw})==5,"five-row reformulation");
}
template<class F> void rejects(F test,const char *message){
    try {test();} catch (const runtime_error &e) {require(string(e.what())==message,"wrong rejection");return;}
    throw runtime_error("negative control accepted");
}
int main(){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    int line=0;
    try{
        for(Z q=2;q*q<=p;++q)require(p%q!=0,"modulus");
        M H;for(V& r:H){row(r);for(Z x:r)require(x*x==1,"H sign");}
        for(int j=0;j<n;++j)for(int i=0;i<=j;++i)require(bil(H[i],H[j])==(i==j?n:0),"Gram");
        array<V,5> sig;
        for(auto& s:sig){
            row(s);orient(s);
            for(int i=0;i<n;++i)require(s[i]!=i&&s[s[i]]==i,"sigma");
        }
        int ct;require(bool(cin>>ct)&&ct>0,"record count");
        int plus=0,minus=0,identity=0,example=0;
        array<int,4> ranks{};
        Surface env;
        for(line=1;line<=ct;++line){
            Case c;
            require(bool(cin>>c.i>>c.first>>c.fb),"short header");
            require(c.i>=0&&c.i<5&&c.first>=0&&c.first<n&&(c.fb==0||c.fb==1),"record header");
            for(V *r:{&c.pi,&c.C,&c.s,&c.v,&c.w})row(*r);
            for(auto& r:c.R){row(r);require(reduced(r),"R residue");}
            row(c.a);
            require(reduced(c.a)&&reduced(c.v)&&reduced(c.w),"vector residue");
            orient(c.pi);
            require(c.pi[0]==c.first,"first image");
            int sign=orient(c.C);
            for(auto z:c.s){require(z==1||z==-1,"frame sign");sign*=z;}
            if(c.fb)++(sign==1?plus:minus);
            else {require(c.C==ident&&c.s==ones,"identity");++identity;}
            for(int i=0;i<n;++i)for(int j=0;j<n;++j)env.X[i][j]=H[i][c.pi[j]];
            env.sigma=sig[c.i];
            require(env.regular(),"regularity");
            const Diags D=env.build(c.C,c.s);
            proof(D,c);
            if(c.fb){
                auto h=polar(env.build(ident,ones),base);
                ++ranks.at(dim({h[0],h[1],h[2]}));
                if(c.i==2&&c.pi==V{7,0,2,4,8,10,5,3,11,6,1,9}){
                    ++example;
                    require(h[1]==h[2]&&h[1]==lin(-8,h[0],0,h[0]),"rank-one identity example");
                }
            }
            if(line==1){
                Case t=c;t.R[1]=t.R[0];rejects([&]{proof(D,t);},"singular basis change");
                t=c;t.v[0]=(t.v[0]+1)%p;rejects([&]{proof(D,t);},"root tangent");
                t=c;t.a={0,0};rejects([&]{proof(D,t);},"child pivot");
                t=c;t.w.fill(0);rejects([&]{proof(D,t);},"child transverse");
            }
        }
        require(example==1,"missing pinned example");
        string tail;require(!(cin>>tail)&&cin.eof(),"trailing data");
        cout<<"PASS pinned example at sigma 2, first 7, both identity mark rows equal -8 times norm row\n";
        cout<<"PASS "<<ct<<" exact polar flags and ambient regularity checks modulo "<<p<<"\n";
        cout<<"implicit identity "<<identity<<" explicit positive "<<plus<<" explicit negative "<<minus<<"\n";
        cout<<"identity-frame gradient ranks among explicit fallbacks (0,1,2,3):";
        for(int k:ranks)cout<<" "<<k;
        cout<<"\nPASS negative controls: singular basis, bad tangent, zero child pivot and missing transversality\n";
    }catch(const exception& e){cerr<<"record "<<line<<": "<<e.what()<<"\n";return 1;}
}
