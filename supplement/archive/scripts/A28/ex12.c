// Exhaustive order-12 check. Every labeled order-12 Hadamard matrix (X, sigma) is equivalent, under row/column signs
// (which do not affect goodness) and simultaneous relabeling of the 12 indices, to (H Pi, sigma) with Pi a column
// permutation of the fixed Paley matrix H and sigma one of 5 orbit representatives under the row automorphism group.
// For every Pi (12! per sigma) we look for a coordinate 4-set admitting a continuous distinguished frame (bad6.bin).
// Usage: ex12 <sigma index 0..4> <first column image 0..11>. Enumerates Pi with Pi[0] fixed.
#include <stdio.h>
#include <stdlib.h>
static unsigned char *bad; static int H[12][12], sg[12], P[12];
static int Q[4495][4]; static int nq;
int main(int argc,char**argv){
  int si=atoi(argv[1]), f0=atoi(argv[2]);
  bad=malloc(1<<24); FILE*f=fopen("bad6.bin","rb"); if(fread(bad,1,1<<24,f)!=(1<<24)) return 1; fclose(f);
  f=fopen("h12.txt","r"); for(int i=0;i<144;i++) if(fscanf(f,"%d",&H[i/12][i%12])!=1) return 1; fclose(f);
  f=fopen("sig.txt","r"); for(int r=0;r<=si;r++) for(int i=0;i<12;i++) if(fscanf(f,"%d",&sg[i])!=1) return 1; fclose(f);
  nq=0; for(int a=0;a<12;a++)for(int b=a+1;b<12;b++)for(int c=b+1;c<12;c++)for(int d=c+1;d<12;d++){Q[nq][0]=a;Q[nq][1]=b;Q[nq][2]=c;Q[nq][3]=d;nq++;}
  // remaining 11 images in increasing order, then next_permutation over P[1..11]
  P[0]=f0; int k=1; for(int v=0;v<12;v++) if(v!=f0) P[k++]=v;
  long long cnt=0, nobad=0, sumfirst=0; int t[12][12];
  while(1){
    cnt++;
    int X[12][12]; for(int u=0;u<12;u++) for(int v=0;v<12;v++) X[u][v]=H[u][P[v]];
    for(int u=0;u<12;u++) for(int v=u+1;v<12;v++){
      int b0=X[u][v]*X[v][v]<0, b1=X[v][u]*X[u][u]<0, b2=X[u][sg[v]]*X[v][sg[v]]<0, b3=X[v][sg[u]]*X[u][sg[u]]<0;
      t[u][v]=b0|b1<<1|b2<<2|b3<<3; }
    int g=-1;
    for(int q=0;q<nq;q++){ int a=Q[q][0],b=Q[q][1],c=Q[q][2],d=Q[q][3];
      long idx=(((((long)t[a][b]*16+t[a][c])*16+t[a][d])*16+t[b][c])*16+t[b][d])*16+t[c][d];
      if(!bad[idx]){g=q;break;} }
    if(g<0){ nobad++; if(nobad<=5){printf("NO GOOD 4-SET: sigma %d Pi",si); for(int i=0;i<12;i++)printf(" %d",P[i]); printf("\n"); fflush(stdout);} }
    else sumfirst+=g;
    // next permutation of P[1..11]
    int i=10; while(i>=1 && P[i]>P[i+1]) i--; if(i<1) break;
    int j=11; while(P[j]<P[i]) j--; int tmp=P[i];P[i]=P[j];P[j]=tmp;
    for(int l=i+1,r=11;l<r;l++,r--){tmp=P[l];P[l]=P[r];P[r]=tmp;}
  }
  printf("sigma %d first %d: labelings %lld, with no good coordinate 4-set %lld, mean index of first good 4-set %.2f\n",si,f0,cnt,nobad,(double)sumfirst/(cnt-nobad));
}
