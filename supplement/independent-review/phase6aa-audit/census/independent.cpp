// Independent fixed order-12 enumeration for Criterion 32.3.
// No input from the upstream flag program apart from the matrix and five marks.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>
using std::array;
using std::cout;
using std::cerr;
using std::string;
using U=uint64_t;
#ifdef SECOND_FIELD
constexpr int p=10007;
#else
constexpr int p=8191;
#endif
static_assert(12LL*(p-1)*(p-1)<2147483647);
constexpr int n=12;
using W=array<int,n>;
static void require(bool b){ if(!b){cerr<<"invariant failure\n";std::abort();} }
static inline int mod(int a){int x=a%p;return x+(x<0?p:0);}
static int inv[p];
static int H[n][n],sg[n],sgn[8][8];
static W id;
static int parity(const W& pi){
    int d=1;
    for(int i=0;i<n;++i)for(int j=0;j<i;++j)if(pi[j]>pi[i]) d=-d;
    return d;
}
static void init(const char* hf,const char* sf,int si){
    for(int i=2;i*i<=p;++i)require(p%i!=0);
    inv[1]=1;
    for(int i=2;i<p;++i){inv[i]=p-p/i*inv[p%i]%p;require(i*inv[i]%p==1);}
    std::ifstream h(hf),s(sf);
    for(auto &row:H)for(auto &a:row)require(bool(h>>a) && (a==1 || a==-1));
    for(int m=0;m<=si;++m)for(int &a:sg)require(bool(s>>a)&&a>=0&&a<n);
    for(int i=0;i<n;++i){
        id[i]=i;
        for(int j=0;j<n;++j)require(std::inner_product(H[i],H[i]+n,H[j],0)==12*(i==j));
        require(sg[sg[i]]==i && sg[i]!=i && ((i<4)==(sg[i]<4)));
    }
    // Sign of imaginary product e_b e_j. Output index is b xor j.
    for(int i=0;i<8;++i){sgn[0][i]=sgn[i][0]=1;if(i)sgn[i][i]=-1;}
    for(string f:{"123","145","176","246","257","347","365"})for(int i=0;i<3;++i){
        int a=f[i]-48,b=f[(i+1)%3]-48;
        require((a^b)==f[(i+2)%3]-48 && !sgn[a][b]);
        sgn[a][b]=1;sgn[b][a]=-1;
    }
    for(auto &r:sgn)for(int a:r)require(a==1 || a==-1);
}
static inline U mix(U x){
    x=(x^(x>>30))*UINT64_C(0xbf58476d1ce4e5b9);
    x=(x^(x>>27))*UINT64_C(0x94d049bb133111eb);
    return x^(x>>31);
}
struct Stream {
    U x;
    U next(){x+=UINT64_C(0xd1b54a32d192ed03);return mix(x);}
};
// Off-diagonal entries of the two integer Gram matrices. Diagonals are fixed.
template<int k> using Pair=array<int8_t,k*(k-1)>;
using O=Pair<8>;
using Q=Pair<4>;
template<int k> static Pair<k> block(const W& pm,const W& pi,const W& sign){
    constexpr int o=k==8?4:0;
    Pair<k> out{};
    for(int i=0;i<k;++i){
        int row=pi[i+o];
        for(int m=0;m<2;++m){
            int c=pm[m?sg[row]:row];
            int z[k];
            for(int b=0;b<k;++b){
                int j=i^b;
                z[b]=sgn[b][j]*sign[j+o]*H[pi[j+o]][c]; // common output sign cancels
            }
            int l=m*(k*(k-1)/2);
            for(int b=0;b<k;++b)for(int a=0;a<b;++a)out[l++]+=z[a]*z[b];
        }
    }
    return out;
}
// From restrictions to the last eight rows. Immutable table of row contributions.
static O part[8][12][12];
static void prepare(){
    for(int i=0;i<8;++i)for(int c=0;c<12;++c)for(int t=0;t<12;++t){
        int l=0;
        for(int j:{c,t})for(int b=0;b<8;++b)for(int a=0;a<b;++a){
            int r=i^a,s=i^b;
            part[i][c][t][l++]=sgn[a][r]*H[4+r][j]*sgn[b][s]*H[4+s][j];
        }
    }
}
static O tail(const W& pm){
    O a{};
    for(int i=4;i<12;++i){
        auto &b=part[i-4][pm[i]][pm[sg[i]]];
        for(int j=0;j<56;++j)a[j]+=b[j];
    }
    return a;
}
// Compute exact ambient marking Gram on a subset of edges. Positive determinant
// here implies positive determinant on all edges, by independence on restriction.
static bool regular(const W& pm,int first){
    int u=0,v=0,w=0;
    for(int i=first;i<12;i++)for(int j=first;j<i;j++){
        auto grad=[&](int a,int b){return H[j][pm[a]]*H[i][pm[a]]-H[i][pm[b]]*H[j][pm[b]];};
        int x=grad(i,j),y=grad(sg[i],sg[j]);
        u+=x*x;v+=y*y;w+=x*y;
    }
    return u*v>w*w;
}
// Forward elimination plus back substitution, free columns kept in index order.
template<int m> struct Elim {
    using V=array<int,m>;
    V rows[4];
    int piv[4];
    int freecol[m];
    bool eliminate(int k){
        int r=0,f=0;
        for(int c=0;c<m;++c){
            int a=r;
            while(a<k && rows[a][c]==0)++a;
            if(a==k){freecol[f++]=c;continue;}
            if(a!=r)std::swap(rows[a],rows[r]);
            int h=inv[rows[r][c]];
            piv[r]=c;
            for(int j=c+1;j<m;++j)rows[r][j]=rows[r][j]*h%p;
            for(int b=r+1;b<k;++b){
                int l=rows[b][c];if(!l)continue;
                for(int j=c+1;j<m;++j)rows[b][j]=mod(rows[b][j]-l*rows[r][j]);
            }
            ++r;
        }
        return r==k;
    }
    void solve(V& x,int k)const{
        for(int i=k-1;i>=0;--i){
            int s=0;
            for(int j=piv[i]+1;j<m;++j)s+=rows[i][j]*x[j];
            x[piv[i]]=mod(-s);
        }
    }
};
// m=8 uses only octonion-supported velocities; the base remains the full P.
// m=12 uses coordinates in the order octonion first, then quaternion.
template<int m> struct Test {
    using V=array<int,m>;
    using Mat=array<V,m>;
    Mat M[2]{};
    V norm{},mark[2]{};
    template<int k> void put(const Pair<k>& d,int off){
        int l=0;
        for(auto &A:M)for(int b=0;b<k;b++){
            A[off+b][off+b]=k==8?8:-8;
            for(int a=0;a<b;a++)A[off+a][off+b]=A[off+b][off+a]=d[l++];
        }
    }
    bool setup(const O& o,const Q& q,Elim<m>& E){
        put<8>(o,0);
        norm[0]=p-1;
        if constexpr(m==12){ put<4>(q,8);norm[8]=1; }
        E.rows[0]=norm;
        for(int b=0;b<2;b++)for(int j=0;j<m;j++)
            E.rows[b+1][j]=mark[b][j]=mod(M[b][j<8?0:8][j]);
        return E.eliminate(3);
    }
    static int dot(const V& x,const V& y){
        int s=0;
        for(int j=0;j<m;++j)s+=x[j]*y[j];
        return mod(s);
    }
    static V G(V v){
        for(int j=0;j<8;++j)v[j]=mod(-v[j]);
        return v;
    }
    static V mv(const Mat& A,const V& x){
        V y;
        for(int j=0;j<m;++j)y[j]=dot(A[j],x);
        return y;
    }
    // Status 1..5: restricted gradient, zero pivot, rank T1, transverse, quadratic test.
    int attempt(const Elim<m>& E,U seed)const{
        Stream rng{seed};
        V v{};
        for(int j=0;j<m-3;j++)v[E.freecol[j]]=rng.next()%p;
        E.solve(v,3);
        V gv=G(v);
        int g=dot(gv,v);
        if(!g)return 2;
        int h[2]; Elim<m> W;
        for(int i=0;i<2;i++){
            V z=mv(M[i],v);
            h[i]=dot(z,v)*inv[g]%p;
            for(int j=0;j<m;j++){
                W.rows[i][j]=mod(mark[i][j]-h[i]*norm[j]);
                W.rows[i+2][j]=mod(z[j]-h[i]*gv[j]);
            }
        }
        if(!W.eliminate(4))return 3;
        bool transverse=false,indep=false;
        int x=0,y=0;
        // Two independent value pairs suffice. If unlucky, inspect mixed polar
        // coordinates too. Never certify success using a failed minor.
        V basis[m-4],cols[2][m-4];
        auto sample=[&](int a,int b){
            if(!x&&!y){x=a;y=b;}
            else if(mod(x*b-y*a))indep=true;
        };
        for(int j=0;j<m-4;++j){
            V z{};
            z[W.freecol[j]]=1; W.solve(z,4);
            basis[j]=z;
            transverse|=dot(norm,z)!=0;
            if(!indep){
                V gz=G(z);
                for(int i=0;i<2;i++){
                    auto a=mv(M[i],z);
                    for(int l=0;l<m;++l)cols[i][j][l]=mod(a[l]-h[i]*gz[l]);
                }
                for(int r=j;r>=0 && !indep;--r)
                    sample(dot(basis[r],cols[0][j]),dot(basis[r],cols[1][j]));
            }
            if(indep&&transverse)return 0;
        }
        return transverse?5:4;
    }
    int test(const O& o,const Q& q,int tries){
        Elim<m> E;
        if(!setup(o,q,E))return 1;
        int code=0;
        for(int i=0;i<tries;i++){
            code=attempt(E,UINT64_C(0xce72baaf414a0f09)+i);
            if(!code)return 0;
        }
        return code;
    }
};

struct Entry{O key;int state=0;};
static Entry cache[1<<16];
static U hits,miss,hashins;
static int cached(const O& o){
#ifdef SECOND_FIELD
    // Recompute all octonion tests, without lookup, at a second prime.
    ++miss;
    Test<8> direct;
    return direct.test(o,Q{},3);
#endif
    U h=17;
    for(int j=0;j<56;j+=8){
        U z=0;
        for(int i=j;i<j+8;i++)z=(z<<8)|uint8_t(o[i]);
        h=(h^z)*UINT64_C(0xd6e8feb86659fd93);
    }
    auto &e=cache[(h^(h>>32)^(h>>16))&65535];
    if(e.state && e.key==o){hits++;return e.state-1;}
    if(e.state)hashins++;
    miss++;
    Test<8> t;
    e.key=o;e.state=1+t.test(o,Q{},3);
    return e.state-1;
}
static W pos,neg;
static int fallback(const W& pm,int orientation,U seed){
    Stream g{seed};
    for(int k=1;k<=32;++k){
        W pi=id,s;
        for(int i=11;i>0;--i)std::swap(pi[i],pi[g.next()%(i+1)]);
        int d=parity(pi);
        for(int i=1;i<12;++i){s[i]=(g.next()&1)?-1:1;d*=s[i];}
        s[0]=d*orientation;
        require(parity(pi)*std::accumulate(s.begin(),s.end(),1,std::multiplies<int>())==orientation);
        Test<12> t;
        if(!t.test(block<8>(pm,pi,s),block<4>(pm,pi,s),4))return k;
    }
    return 0;
}
struct Prefix {
    W pi;
    Q q[2];
    int idx[2]; // earliest equal quaternion pair for that orientation
};
struct Stat {
    U seen=0,regular=0,oct=0,ex[2][6]{},fixed[2]{},more[2]{},fail[2]{};
    int maxtries[2]{};
} stats[12];
static U runs[6]{},fullreg,allsame[2],reused[2],quadchecks[2],parts;
static int si;
static std::ofstream exceptions;
static void process(int mask){
    W pm;
    int a=0,b=4;
    for(int i=0;i<12;i++)if(mask&(1<<i))pm[a++]=i;else pm[b++]=i;
    require(a==4&&b==12);
    Prefix first[24];int size=0;
    do{
        auto &r=first[size];r.pi=pm;
        for(int o=0;o<2;++o){
            r.q[o]=block<4>(pm,id,o?neg:pos);
            int j=0;
            while(j<size&&first[j].q[o]!=r.q[o])++j;
            r.idx[o]=j;
            if(j<size)allsame[o]+=40320;
        }
        size++;
    }while(std::next_permutation(pm.begin(),pm.begin()+4));
    require(size==24);
    int count=0;
    do{
        O key=tail(pm);
        if(count%2048==0){
            require(key==block<8>(pm,id,pos)&&key==block<8>(pm,id,neg));
        }
        ++count;
        int state=cached(key);runs[state]++;
        bool reg=regular(pm,4);
        if(!reg)fullreg++;
        if(!state&&reg){
            for(int k=0;k<4;++k){
                auto &s=stats[pm[k]];
                s.regular+=6; s.seen+=6;s.oct+=6;
            }
            continue;
        }
        int result[2][24];
        for(int j=0;j<24;j++){
            W arg=pm;const auto& f=first[j];
            std::copy_n(f.pi.begin(),4,arg.begin());
            auto &s=stats[arg[0]];
            s.seen++;
            if(reg||regular(arg,0))s.regular++;
            if(!state){s.oct++;continue;}
            for(int o=0;o<2;++o){
                int t;
                if(f.idx[o]<j && p==8191){t=result[o][f.idx[o]];reused[o]++;}
                else{
                    Test<12> test;
                    t=test.test(key,f.q[o],8);
                    quadchecks[o]++;
                }
                result[o][j]=t;
                if(!t){s.fixed[o]++;continue;}
                s.ex[o][t]++;
                if(!o){
                    exceptions<<si;
                    for(int v:arg)exceptions<<" "<<v;
                    exceptions<<"\n";
                }
                U seed=si+1;
                for(int v:arg)seed=seed*13+v;
                int k=fallback(arg,o?-1:1,seed*3+o);
                if(k){s.more[o]++;s.maxtries[o]=std::max(s.maxtries[o],k);}
                else{s.fail[o]++;cerr<<"no certificate "<<si<<" "<<o<<" ";for(int v:arg)cerr<<v<<" ";cerr<<"\n";}
            }
        }
    }while(std::next_permutation(pm.begin()+4,pm.end()));
    require(count==40320);
    parts++;
}
int main(int argc,char**argv){
    if(argc!=6)return 2;
    si=std::stoi(argv[3]);int limit=std::stoi(argv[4]);
    require(si>=0&&si<5&&limit>=1&&limit<=495);
    init(argv[1],argv[2],si);
    exceptions.open(argv[5]);require(bool(exceptions));
    pos.fill(1);neg=pos;neg[0]=-1;
    prepare();
    for(int m=0;m<4096 && parts<(U)limit;m++)if(__builtin_popcount((unsigned)m)==4)process(m);
    exceptions.close();require(bool(exceptions));
    require(parts==(U)limit && hits+miss==parts*40320);
    cout<<"sigma "<<si<<" subsets "<<parts<<" cache hits "<<hits<<" misses "<<miss<<" replacements "<<hashins<<" full_regular_check "<<fullreg<<"\n";
    cout<<"octonion";
    for(U v:runs)cout<<" "<<v;
    cout<<"\n";
    for(int o=0;o<2;o++)cout<<"orientation "<<o<<" equal_prefix_pairs "<<allsame[o]<<" identical_results_reused "<<reused[o]<<" full_checks "<<quadchecks[o]<<"\n";
    for(int j=0;j<n;j++){
        auto &s=stats[j];
        if(limit==495)require(s.seen==39916800);
        require(s.seen==s.regular);
        cout<<"first "<<j<<" total "<<s.seen<<" regular "<<s.regular<<" oct "<<s.oct;
        for(int o=0;o<2;++o){
            cout<<(o?" negative":" positive")<<" fixed "<<s.fixed[o]<<" fallback "<<s.more[o]<<" max "<<s.maxtries[o]<<" failed "<<s.fail[o]<<" stages";
            U ex=0;
            for(int i=1;i<6;++i){cout<<" "<<s.ex[o][i];ex+=s.ex[o][i];}
            require(s.seen==s.oct+s.fixed[o]+ex && ex==s.more[o]+s.fail[o] && !s.fail[o]);
        }
        cout<<"\n";
    }
}
