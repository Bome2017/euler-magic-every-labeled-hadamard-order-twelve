// Stochastic local search for all-bad configurations in the relaxation (lower bounds on its maximum size m*).
// Cost = number of 4-sets that admit a continuous distinguished frame. Moves: change one edge type. Annealing.
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
static unsigned char *bad; static int m, T[64][64];
static inline int tt(int u,int v){return T[u][v];}
static inline int good4(int a,int b,int c,int d){ // a<b<c<d
  long idx=(((((long)tt(a,b)*16+tt(a,c))*16+tt(a,d))*16+tt(b,c))*16+tt(b,d))*16+tt(c,d); return !bad[idx];}
static int sorted4(int *x){ for(int i=0;i<4;i++)for(int j=i+1;j<4;j++) if(x[j]<x[i]){int t=x[i];x[i]=x[j];x[j]=t;} return good4(x[0],x[1],x[2],x[3]);}
static int local(int u,int v){ int s=0; for(int a=0;a<m;a++) if(a!=u&&a!=v) for(int b=a+1;b<m;b++) if(b!=u&&b!=v){int x[4]={u,v,a,b}; s+=sorted4(x);} return s;}
int main(int argc,char**argv){ m=atoi(argv[1]); long iters=atol(argv[2]); srand(atoi(argv[3]));
  bad=malloc(1<<24); FILE*f=fopen("bad6.bin","rb"); if(fread(bad,1,1<<24,f)!=(1<<24)) return 1; fclose(f);
  for(int u=0;u<m;u++) for(int v=u+1;v<m;v++) T[u][v]=rand()%16;
  int cost=0; for(int a=0;a<m;a++)for(int b=a+1;b<m;b++)for(int c=b+1;c<m;c++)for(int d=c+1;d<m;d++) cost+=good4(a,b,c,d);
  double temp=2.0; int best=cost;
  for(long it=0;it<iters && cost>0;it++){
    int u=rand()%m, v=rand()%m; if(u==v) continue; if(u>v){int t=u;u=v;v=t;}
    int old=T[u][v], before=local(u,v); T[u][v]=rand()%16; int after=local(u,v); int dc=after-before;
    if(dc<=0 || exp(-dc/temp)>(double)rand()/RAND_MAX) cost+=dc; else T[u][v]=old;
    if(cost<best) best=cost; temp*=0.999995; if(temp<0.05) temp=0.05; }
  printf("m=%d seed=%s final good 4-sets %d (best %d)\n",m,argv[3],cost,best);
  if(cost==0){ for(int u=0;u<m;u++){for(int v=u+1;v<m;v++) printf("%x",T[u][v]); printf(" ");} printf("\n");}
}
