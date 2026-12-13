// Exhaustive order-12 direct polar-descent flag check (phase 6aa, note 32).
// Every labeled order-12 Hadamard matrix (X, sigma) is equivalent (row/column signs, simultaneous relabeling; note 30 s5)
// to (H Pi, sigma_rep) with H the fixed Paley matrix h12.txt, Pi a column permutation and sigma_rep one of 5 orbit
// representatives (sig.txt). Signs and relabelings move the conjugator C, so it suffices to find, for each (Pi, sigma_rep),
// one conjugator with a successful flag. We use the coordinate-aligned frame C = I (quaternion block = indices 0..3).
// Flag conditions (San 04:41Z steps 1-5; Rational Jets 853961f descent.tex, successful flag for r = 3) are checked over
// GF(p), p = 1000003. C = I is integral, so a modular pass lifts to a rational successful flag (unit pivot minors).
// Usage: ex12flag <sigma index 0..4> <first column image 0..11> [certificate stride]
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef long long ll;
#define PR 1000003LL
static int H[12][12], sg[12], P[12], X[12][12];
static int L[12][12][12]; // L[b][i][k]: coefficient of e_i in e_b * e_k within its block (12x12 block-diagonal generator)
static unsigned long long rs;
static unsigned long long nxt(void){ unsigned long long z=(rs+=0x9E3779B97F4A7C15ULL); z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL; z=(z^(z>>27))*0x94D049BB133111EBULL; return z^(z>>31);}
static ll rnd(void){ return (ll)(nxt()%PR);}
static ll md(ll a){ a%=PR; return a<0?a+PR:a;}
static ll pw(ll a,ll e){ ll r=1; a=md(a); while(e){ if(e&1) r=r*a%PR; a=a*a%PR; e>>=1;} return r;}
static ll inv(ll a){ return pw(a,PR-2);}
// Cayley-Dickson multiplication (a,b)(c,d) = (ac - conj(d) b, d a + b conj(c)) on basis vectors, integer coefficients
static void cdmul(const int*x,const int*y,int n,int*out){
  if(n==1){ out[0]=x[0]*y[0]; return; }
  int h=n/2, cd_[8],cb[8],t1[8],t2[8],t3[8],t4[8];
  for(int i=0;i<h;i++){ cd_[i]=(i==0?y[h+i]:-y[h+i]); cb[i]=(i==0?y[i]:-y[i]); }
  cdmul(x,y,h,t1); cdmul(cd_,x+h,h,t2); cdmul(y+h,x,h,t3); cdmul(x+h,cb,h,t4);
  for(int i=0;i<h;i++){ out[i]=t1[i]-t2[i]; out[h+i]=t3[i]+t4[i]; }
}
static void build_L(void){
  memset(L,0,sizeof L);
  for(int b=0;b<4;b++) for(int k=0;k<4;k++){ int eb[4]={0},ek[4]={0},o[4]; eb[b]=1; ek[k]=1; cdmul(eb,ek,4,o); for(int i=0;i<4;i++) L[b][i][k]=o[i]; }
  for(int b=0;b<8;b++) for(int k=0;k<8;k++){ int eb[8]={0},ek[8]={0},o[8]; eb[b]=1; ek[k]=1; cdmul(eb,ek,8,o); for(int i=0;i<8;i++) L[4+b][4+i][4+k]=o[i]; }
}
typedef ll Mat[12][12];
static ll qf(Mat M,const ll*x){ ll s=0; for(int i=0;i<12;i++){ if(!x[i]) continue; ll t=0; for(int j=0;j<12;j++) t+=M[i][j]*x[j]%PR; s=(s+x[i]*(t%PR))%PR; } return s;}
static ll bf(Mat M,const ll*x,const ll*y){ ll s=0; for(int i=0;i<12;i++){ if(!x[i]) continue; ll t=0; for(int j=0;j<12;j++) t+=M[i][j]*y[j]%PR; s=(s+x[i]*(t%PR))%PR; } return s;}
static void mv(Mat M,const ll*x,ll*o){ for(int i=0;i<12;i++){ ll t=0; for(int j=0;j<12;j++) t+=M[i][j]*x[j]%PR; o[i]=t%PR; } }
// rref of m x 12 rows (copied); returns rank and fills kernel basis kb (12-rank vectors) if kb != NULL
static int rref(ll A_[][12],int m,ll kb[][12],int*nk){
  ll A[6][12]; memcpy(A,A_,sizeof(ll)*12*m); int piv[12],r=0;
  for(int c=0;c<12 && r<m;c++){
    int k=-1; for(int i=r;i<m;i++) if(A[i][c]){k=i;break;} if(k<0) continue;
    if(k!=r) for(int j=0;j<12;j++){ ll t=A[r][j];A[r][j]=A[k][j];A[k][j]=t; }
    ll u=inv(A[r][c]); for(int j=0;j<12;j++) A[r][j]=A[r][j]*u%PR;
    for(int i=0;i<m;i++) if(i!=r && A[i][c]){ ll f=A[i][c]; for(int j=0;j<12;j++) A[i][j]=md(A[i][j]-f*A[r][j]); }
    piv[r++]=c;
  }
  if(kb){ int isp[12]={0}; for(int i=0;i<r;i++) isp[piv[i]]=1; int n=0;
    for(int fc=0;fc<12;fc++) if(!isp[fc]){ for(int j=0;j<12;j++) kb[n][j]=0; kb[n][fc]=1; for(int i=0;i<r;i++) kb[n][piv[i]]=md(-A[i][fc]); n++; }
    *nk=n; }
  return r;
}
static void rcomb(ll kb[][12],int nk,ll*x){ for(int j=0;j<12;j++) x[j]=0; for(int t=0;t<nk;t++){ ll c=rnd(); for(int j=0;j<12;j++) x[j]=(x[j]+c*kb[t][j])%PR; } }
static Mat F[3];
static const ll E[12]={1,0,0,0,1,0,0,0,0,0,0,0};
static ll cv[12],cw[12],cR[3][3],ca1,ca2; // last successful choices (for certificates)
// returns 0 on success, else stage code
static int flag_once(void){
  ll rows[6][12], kb[12][12]; int nk;
  for(int j=0;j<3;j++) mv(F[j],E,rows[j]);
  if(rref(rows,3,kb,&nk)<3) return 1;
  ll v[12]; rcomb(kb,nk,v);
  ll R[3][3]; ll det;
  do{ for(int i=0;i<3;i++) for(int j=0;j<3;j++) R[i][j]=rnd();
      det=md(R[0][0]*md(R[1][1]*R[2][2]-R[1][2]*R[2][1])-R[0][1]*md(R[1][0]*R[2][2]-R[1][2]*R[2][0])+R[0][2]*md(R[1][0]*R[2][1]-R[1][1]*R[2][0])); }while(!det);
  static Mat Fb[3]; for(int i=0;i<3;i++) for(int a=0;a<12;a++) for(int b=0;b<12;b++) Fb[i][a][b]=(R[i][0]*F[0][a][b]+R[i][1]*F[1][a][b]%PR+R[i][2]*F[2][a][b])%PR;
  ll g=qf(Fb[0],v); if(!g) return 2; ll gi=inv(g);
  static Mat H1,H2; ll c1=qf(Fb[1],v)*gi%PR, c2=qf(Fb[2],v)*gi%PR;
  for(int a=0;a<12;a++) for(int b=0;b<12;b++){ H1[a][b]=md(Fb[1][a][b]-c1*Fb[0][a][b]); H2[a][b]=md(Fb[2][a][b]-c2*Fb[0][a][b]); }
  mv(H1,E,rows[0]); mv(H2,E,rows[1]); mv(H1,v,rows[2]); mv(H2,v,rows[3]);
  if(rref(rows,4,kb,&nk)<4) return 3;
  ll w[12]; rcomb(kb,nk,w);
  if(!bf(Fb[0],E,w)) return 4;
  ll h1=qf(H1,w), h2=qf(H2,w); if(!h1 && !h2) return 5;
  ll a1,a2; do{ a1=rnd(); a2=rnd(); }while(!md(a1*h1+a2*h2));
  static Mat G1,J;
  for(int a=0;a<12;a++) for(int b=0;b<12;b++){ G1[a][b]=(a1*H1[a][b]+a2*H2[a][b])%PR; J[a][b]=md(h2*H1[a][b]-h1*H2[a][b]); }
  ll T[6][12]; mv(H1,E,T[0]); mv(H2,E,T[1]); mv(J,v,T[2]); mv(J,w,T[3]);
  if(rref(T,4,NULL,NULL)<4) return 6;
  mv(G1,v,T[4]);
  if(rref(T,5,NULL,NULL)<5) return 7;
  memcpy(cv,v,sizeof cv); memcpy(cw,w,sizeof cw); memcpy(cR,R,sizeof cR); ca1=a1; ca2=a2;
  return 0;
}
static int regular(void){ // pencil.py regular(): Gram determinant of the antisymmetric parts of MD, MA (integers)
  ll gDD=0,gAA=0,gDA=0;
  for(int i=0;i<12;i++) for(int j=i+1;j<12;j++){
    ll fD=(ll)X[j][i]*X[i][i]-(ll)X[i][j]*X[j][j];
    ll fA=(ll)X[j][sg[i]]*X[i][sg[i]]-(ll)X[i][sg[j]]*X[j][sg[j]];
    gDD+=fD*fD; gAA+=fA*fA; gDA+=fD*fA; }
  return gDD*gAA-gDA*gDA!=0;
}
static int fpi[12],fs[12],fpinv[12]; // aligned frame: C[fpi[i]][i]=fs[i]
static void set_identity(void){ for(int i=0;i<12;i++){fpi[i]=i;fs[i]=1;fpinv[i]=i;} }
static void set_random_frame(void){ for(int i=0;i<12;i++) fpi[i]=i; for(int i=11;i>0;i--){ int j=(int)(nxt()%(unsigned long long)(i+1)); int t=fpi[i];fpi[i]=fpi[j];fpi[j]=t; }
  for(int i=0;i<12;i++){ fs[i]=(nxt()&1)?1:-1; fpinv[fpi[i]]=i; } }
static void build_forms(void){
  ll Dm[12][12],Am[12][12]; // Dm[i][b] = (L_b X)_{ii}, Am[i][b] = (L_b X)_{i,sigma i}
  for(int a=0;a<12;a++) for(int b=0;b<12;b++){ int i=fpinv[a]; ll s=0,t=0; for(int j=0;j<12;j++) if(L[b][i][j]){ ll c=(ll)fs[i]*fs[j]*L[b][i][j]; s+=c*X[fpi[j]][a]; t+=c*X[fpi[j]][sg[a]]; } Dm[a][b]=s; Am[a][b]=t; }
  for(int a=0;a<12;a++) for(int b=0;b<12;b++){ ll s=0,t=0; for(int i=0;i<12;i++){ s+=Dm[i][a]*Dm[i][b]; t+=Am[i][a]*Am[i][b]; }
    if(a==b && a<4){ s-=12; t-=12; }
    F[0][a][b]=(a==b)?(a<4?1:PR-1):0; F[1][a][b]=md(s); F[2][a][b]=md(t); }
}
int main(int argc,char**argv){
  int si=atoi(argv[1]), f0=atoi(argv[2]); long long stride=argc>3?atoll(argv[3]):10000000LL;
  build_L();
  FILE*f=fopen("h12.txt","r"); for(int i=0;i<144;i++) if(fscanf(f,"%d",&H[i/12][i%12])!=1) return 1; fclose(f);
  f=fopen("sig.txt","r"); for(int r=0;r<=si;r++) for(int i=0;i<12;i++) if(fscanf(f,"%d",&sg[i])!=1) return 1; fclose(f);
  for(int i=0;i<12;i++){ if(sg[i]==i || sg[sg[i]]!=i) return 2; }
  rs=0x5eed0000ULL+(unsigned long long)(si*12+f0);
  P[0]=f0; int k=1; for(int v=0;v<12;v++) if(v!=f0) P[k++]=v;
  long long nfb=0; FILE*fbf; long long cnt=0,nonreg=0,pass1=0,passr=0,fail=0, stage[8]={0};
  char fn[64]; sprintf(fn,"cert_s%d_f%d.txt",si,f0); FILE*cf=fopen(fn,"w");
  sprintf(fn,"fail_s%d_f%d.txt",si,f0); FILE*ff=fopen(fn,"w"); sprintf(fn,"fallback_s%d_f%d.txt",si,f0); fbf=fopen(fn,"w");
  while(1){
    cnt++;
    for(int i=0;i<12;i++) for(int j=0;j<12;j++) X[i][j]=H[i][P[j]];
    if(!regular()) nonreg++;
    else {
      int ok=0, fr;
      for(fr=0;fr<20 && !ok;fr++){
        if(fr==0) set_identity(); else set_random_frame();
        build_forms();
        for(int t=0;t<(fr==0?8:4);t++){ int s=flag_once(); if(!s){ if(fr==0 && t==0) pass1++; else passr++; ok=1; break; } stage[s]++; if(s==1) break; }
      }
      if(ok && fr>1){ nfb++; for(int j=0;j<12;j++) fprintf(fbf,"%d ",P[j]); fprintf(fbf,"| pi"); for(int j=0;j<12;j++) fprintf(fbf," %d",fpi[j]); fprintf(fbf," | s"); for(int j=0;j<12;j++) fprintf(fbf," %d",fs[j]);
        fprintf(fbf," | v"); for(int j=0;j<12;j++) fprintf(fbf," %lld",cv[j]); fprintf(fbf," | w"); for(int j=0;j<12;j++) fprintf(fbf," %lld",cw[j]);
        fprintf(fbf," | R"); for(int i=0;i<3;i++) for(int j=0;j<3;j++) fprintf(fbf," %lld",cR[i][j]); fprintf(fbf," | a %lld %lld\n",ca1,ca2); }
      if(!ok){ fail++; for(int j=0;j<12;j++) fprintf(ff,"%d ",P[j]); fprintf(ff,"\n"); fflush(ff); }
      else if(cnt%stride==1 && fpi[0]==0 && fpi[11]==11 && fs[0]==1 && fs[11]==1){ fprintf(cf,"%d %d |",si,f0); for(int j=0;j<12;j++) fprintf(cf," %d",P[j]); fprintf(cf," | v");
        for(int j=0;j<12;j++) fprintf(cf," %lld",cv[j]); fprintf(cf," | w"); for(int j=0;j<12;j++) fprintf(cf," %lld",cw[j]);
        fprintf(cf," | R"); for(int i=0;i<3;i++) for(int j=0;j<3;j++) fprintf(cf," %lld",cR[i][j]); fprintf(cf," | a %lld %lld\n",ca1,ca2); }
    }
    // next permutation of P[1..11]
    int i=10; while(i>=1 && P[i]>P[i+1]) i--; if(i<1) break;
    int j=11; while(P[j]<P[i]) j--; int t=P[i];P[i]=P[j];P[j]=t;
    for(int a=i+1,b=11;a<b;a++,b--){ t=P[a];P[a]=P[b];P[b]=t; }
  }
  fclose(cf); fclose(ff); fclose(fbf);
  printf("sigma %d first %d: fallback_frames %lld labelings %lld nonregular %lld pass_first_try %lld pass_after_retry %lld FAIL %lld | failed attempts by stage gradient %lld G0v %lld rank4 %lld BG0w %lld childeval %lld rankJw %lld rankG1v %lld\n",
    si,f0,nfb,cnt,nonreg,pass1,passr,fail,stage[1],stage[2],stage[3],stage[4],stage[5],stage[6],stage[7]);
  return 0;
}
