// Reuse only the upstream finite-field constructor. These are fresh records,
// never represented as the missing original 60-job RNG stream.
#define main upstream_job
#include "../inputs/scripts/A30/ex12flag.c"
#undef main
#include <assert.h>

static int marks[5][12];
int main(void){
  build_L();
  for(int i=0;i<12;i++)for(int j=0;j<12;j++)assert(scanf("%d",&H[i][j])==1);
  for(int i=0;i<5;i++)for(int j=0;j<12;j++)assert(scanf("%d",&marks[i][j])==1);
  int n;assert(scanf("%d",&n)==1 && n==150783);
  for(int k=0;k<n;k++){
    int si,fb;assert(scanf("%d %d",&si,&fb)==2 && si>=0 && si<5 && (fb==0||fb==1));
    memcpy(sg,marks[si],sizeof sg);
    rs=0x91ac75ULL+(unsigned long long)si;
    for(int i=0;i<12;i++){
      assert(scanf("%d",&P[i])==1 && P[i]>=0 && P[i]<12);
      rs=rs*13+(unsigned long long)P[i];
    }
    for(int i=0;i<12;i++)for(int j=0;j<12;j++)X[i][j]=H[i][P[j]];
    assert(regular());
    int ok=0;
    for(int frame=0;frame<(fb?20:1)&&!ok;frame++){
      if(fb)set_random_frame();else set_identity();
      build_forms();
      for(int t=0;t<16;t++){
        int code=flag_once();
        if(!code){ok=1;break;}
        if(code==1)break;
      }
    }
    assert(ok);
    printf("%d %d %d",si,P[0],fb);
    for(int j=0;j<12;j++)printf(" %d",P[j]);
    for(int j=0;j<12;j++)printf(" %d",fpi[j]);
    for(int j=0;j<12;j++)printf(" %d",fs[j]);
    for(int j=0;j<12;j++)printf(" %lld",cv[j]);
    for(int j=0;j<12;j++)printf(" %lld",cw[j]);
    for(int i=0;i<3;i++)for(int j=0;j<3;j++)printf(" %lld",cR[i][j]);
    printf(" %lld %lld\n",ca1,ca2);
  }
  return ferror(stdout)?1:0;
}
