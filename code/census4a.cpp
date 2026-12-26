// Exact census of n = a^4+b^4+c^4+d^4 (1<=a<=b<=c<=d), n <= NMAX, by windows with dense counters.
// usage: census4a NMAX WINDOW > out ; prints cumulative stats at every multiple of 10^10 that is a window boundary
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cmath>
#include <vector>
#include <cstring>
#include <omp.h>
typedef unsigned long long u64; typedef long long i64;
static u64 P4[1100];
static inline u64 root4_floor(u64 x){ // largest d with d^4<=x
  u64 d=(u64)sqrt(sqrt((double)x)); while(P4[d+1]<=x) d++; while(P4[d]>x) d--; return d; }
int main(int argc,char**argv){
  u64 NMAX=strtoull(argv[1],0,10), W=strtoull(argv[2],0,10);
  for(u64 i=0;i<1100;i++) P4[i]=i*i*i*i;
  std::vector<uint8_t> U(W); std::vector<uint16_t> O(W);
  u64 hist[256]={0}, firstocc[256]={0}, firstord[256]={0}; u64 distinct=0, entries=0, ordsum=0, maxord=0, maxordn=0;
  FILE* cand=fopen("candidates_u_ge_8.txt","w");
  u64 nwin=(NMAX+W-1)/W;
  for(u64 w=0;w<nwin;w++){
    u64 lo=w*W+1, hi=std::min(NMAX+1,(w+1)*W+1); // [lo,hi)
    if(w==0){} 
    memset(U.data(),0,hi-lo); memset(O.data(),0,(hi-lo)*2);
    u64 amax=root4_floor(hi/4+1);
    #pragma omp parallel for schedule(dynamic,1)
    for(int a=1;a<=(int)amax+1;a++){
      for(u64 b=a;P4[a]+P4[b]*3<hi;b++){
        for(u64 c=b;P4[a]+P4[b]+P4[c]*2<hi;c++){
          u64 s=P4[a]+P4[b]+P4[c];
          u64 dmin=c; if(lo>s){ u64 need=lo-s; u64 r=root4_floor(need); if(P4[r]<need) r++; if(r>dmin) dmin=r; }
          u64 dmax=root4_floor(hi-1-s); // s<=hi-1-c^4 guaranteed
          for(u64 d=dmin;d<=dmax;d++){
            u64 n=s+P4[d]; // in [lo,hi)
            // ordered weight 24/prod(mult!)
            int wt;
            u64 x[4]={(u64)a,b,c,d}; int eq=0; // runs
            // multiplicities of sorted x
            int m[4]; int k=0; m[0]=1; for(int i=1;i<4;i++){ if(x[i]==x[i-1]) m[k]++; else m[++k]=1; }
            int den=1; for(int i=0;i<=k;i++){ int f=1; for(int j=2;j<=m[i];j++) f*=j; den*=f; }
            wt=24/den;
            __atomic_fetch_add(&U[n-lo],(uint8_t)1,__ATOMIC_RELAXED);
            __atomic_fetch_add(&O[n-lo],(uint16_t)wt,__ATOMIC_RELAXED);
          }
        }
      }
    }
    for(u64 i=0;i<hi-lo;i++){
      unsigned u=U[i]; hist[u]++; if(u){ distinct++; entries+=u; unsigned o=O[i]; ordsum+=o; u64 n=lo+i;
        if(!firstocc[u]) firstocc[u]=n; if(o>maxord){maxord=o;maxordn=n;}
        if(u>=8) fprintf(cand,"%llu %u %u\n",n,u,o); }
    }
    if(hi%10000000000ULL==1 || hi==NMAX+1){
      u64 B=hi-1; printf("CHECK n<=%llu distinct=%llu entries=%llu ordsum=%llu maxord=%llu at %llu\nhist:",B,distinct,entries,ordsum,maxord,maxordn);
      for(int u=1;u<256;u++) if(hist[u]) printf(" %d:%llu",u,hist[u]); printf("\nfirst:");
      for(int u=1;u<256;u++) if(firstocc[u]) printf(" %d@%llu",u,firstocc[u]); printf("\n"); fflush(stdout); fflush(cand);
    }
  }
}
