// Exact search of the relaxation: unit-diagonal sign patterns N_D, N_A on m vertices (no Hadamard or sigma
// constraint) such that EVERY 4-set fails the continuous distinguished-frame criterion. Row-sign normalization
// N_D[0,k] = +1 for k >= 1. Reports, for each m, whether such a configuration exists and how many search nodes.
#include <stdio.h>
#include <stdlib.h>
static unsigned char *bad; static int m, T[32][32]; static long long nodes; static int found;
static int ok(int c,int k){ for(int a=0;a<c;a++) for(int b=a+1;b<c;b++){
  long idx=((((((long)T[a][b]*16+T[a][c])*16+T[a][k])*16+T[b][c])*16+T[b][k])*16+T[c][k]);
  if(!bad[idx]) return 0;} return 1;}
static void dfs(int k,int c){ nodes++; if(found) return;
  if(k==m){found=1; return;}
  if(c==k){dfs(k+1,0);return;}
  for(int t=0;t<16;t++){ if(c==0 && (t&1)) continue; T[c][k]=t; if(c>=2 && !ok(c,k)) continue; dfs(k,c+1); if(found) return;}}
int main(int argc,char**argv){ bad=malloc(1<<24); FILE*f=fopen("bad6.bin","rb"); fread(bad,1,1<<24,f); fclose(f);
  for(m=4;m<=atoi(argv[1]);m++){ found=0; nodes=0; dfs(1,0);
    printf("m=%d: all-bad configuration %s (%lld nodes)\n",m,found?"EXISTS":"does not exist",nodes); fflush(stdout);
    if(found){ for(int u=0;u<m;u++){for(int v=u+1;v<m;v++) printf("%x",T[u][v]); printf(" ");} printf("\n"); fflush(stdout);} else break;}
}
