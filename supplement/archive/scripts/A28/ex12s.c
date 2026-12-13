// Full statistics over every reduced order-12 labeling (H Pi, sigma_rep): number of good coordinate 4-sets (all 495)
// and of good sigma-invariant 4-sets {i, s i, j, s j} (15). Usage: ex12s <sigma idx> <first image>  or  ex12s <sigma idx> -1 p0..p11
#include <stdio.h>
#include <stdlib.h>
static unsigned char *bad; static int H[12][12], sg[12], P[12]; static int Q[495][4], inv[495];
static int count(int *ginv){ int X[12][12], t[12][12];
  for(int u=0;u<12;u++) for(int v=0;v<12;v++) X[u][v]=H[u][P[v]];
  for(int u=0;u<12;u++) for(int v=u+1;v<12;v++){
    int b0=X[u][v]*X[v][v]<0, b1=X[v][u]*X[u][u]<0, b2=X[u][sg[v]]*X[v][sg[v]]<0, b3=X[v][sg[u]]*X[u][sg[u]]<0;
    t[u][v]=b0|b1<<1|b2<<2|b3<<3; }
  int g=0; *ginv=0;
  for(int q=0;q<495;q++){ int a=Q[q][0],b=Q[q][1],c=Q[q][2],d=Q[q][3];
    long idx=(((((long)t[a][b]*16+t[a][c])*16+t[a][d])*16+t[b][c])*16+t[b][d])*16+t[c][d];
    if(!bad[idx]){g++; *ginv+=inv[q];} }
  return g; }
int main(int argc,char**argv){
  int si=atoi(argv[1]), f0=atoi(argv[2]);
  bad=malloc(1<<24); FILE*f=fopen("bad6.bin","rb"); if(fread(bad,1,1<<24,f)!=(1<<24)) return 1; fclose(f);
  f=fopen("h12.txt","r"); for(int i=0;i<144;i++) if(fscanf(f,"%d",&H[i/12][i%12])!=1) return 1; fclose(f);
  f=fopen("sig.txt","r"); for(int r=0;r<=si;r++) for(int i=0;i<12;i++) if(fscanf(f,"%d",&sg[i])!=1) return 1; fclose(f);
  int nq=0; for(int a=0;a<12;a++)for(int b=a+1;b<12;b++)for(int c=b+1;c<12;c++)for(int d=c+1;d<12;d++){
    Q[nq][0]=a;Q[nq][1]=b;Q[nq][2]=c;Q[nq][3]=d;
    int s=(sg[a]==b||sg[a]==c||sg[a]==d)&&(sg[b]==a||sg[b]==c||sg[b]==d)&&(sg[c]==a||sg[c]==b||sg[c]==d); inv[nq]=s; nq++;}
  int gi;
  if(f0<0){ for(int i=0;i<12;i++) P[i]=atoi(argv[3+i]); int g=count(&gi); printf("%d %d\n",g,gi); return 0; }
  P[0]=f0; int k=1; for(int v=0;v<12;v++) if(v!=f0) P[k++]=v;
  long long cnt=0, noinv=0, hist[496]={0}; int gmin=999;
  while(1){ cnt++; int g=count(&gi); hist[g]++; if(gi==0) noinv++;
    if(g<gmin){gmin=g; printf("min so far %d at sigma %d Pi",g,si); for(int i=0;i<12;i++)printf(" %d",P[i]); printf("\n");}
    int i=10; while(i>=1 && P[i]>P[i+1]) i--; if(i<1) break;
    int j=11; while(P[j]<P[i]) j--; int tmp=P[i];P[i]=P[j];P[j]=tmp;
    for(int l=i+1,r=11;l<r;l++,r--){tmp=P[l];P[l]=P[r];P[r]=tmp;} }
  printf("STAT sigma %d first %d labelings %lld min_good %d no_sigma_invariant_good %lld HIST",si,f0,cnt,gmin,noinv);
  for(int g=0;g<=495;g++) if(hist[g]) printf(" %d:%lld",g,hist[g]); printf("\n");
}
