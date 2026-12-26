// Independent referee for the census of n = a^4+b^4+c^4+d^4 (a<=b<=c<=d). Different decomposition from census4a:
//  mode T N          : total number of quadruples with sum <= N, by counting d for each (a,b,c)  [no windows, no dense array]
//  mode W lo hi      : exact histogram of u(n) for n in [lo,hi): quadruple = pair (a,b) + pair (c,d), b<=c, pairs sorted by value
//  mode C file       : recompute u(n) for every n in file (first column) by a 2-sum lookup over pair sums
#include <bits/stdc++.h>
using namespace std; typedef unsigned long long u64;
struct Pr{u64 v;int x,y;};
static vector<Pr> pairs;
static void build(u64 N){ for(u64 a=1;a<=1000;a++)for(u64 b=a;b<=1000;b++){u64 v=a*a*a*a+b*b*b*b; if(v<=N)pairs.push_back({v,(int)a,(int)b});} sort(pairs.begin(),pairs.end(),[](const Pr&p,const Pr&q){return p.v<q.v;}); }
int main(int argc,char**argv){
  string mode=argv[1];
  if(mode=="T"){
    u64 N=strtoull(argv[2],0,10); unsigned __int128 tot=0;
    vector<u64> P(1100); for(u64 i=0;i<1100;i++)P[i]=i*i*i*i;
    #pragma omp parallel for schedule(dynamic,1) reduction(+:tot)
    for(int a=1;a<=1000;a++){ for(u64 b=a;b<=1000;b++){ for(u64 c=b;c<=1000;c++){ u64 s=P[a]+P[b]+P[c]; if(s+P[c]>N)break;
      // number of d>=c with s+d^4<=N : binary search
      u64 lo=c,hi=1001; while(lo<hi){u64 m=(lo+hi)/2; if(s+P[m]<=N)lo=m+1; else hi=m;} tot+=lo-c; }}}
    printf("T N=%llu quadruples=%llu\n",N,(u64)tot); return 0; }
  if(mode=="W"){
    u64 lo=strtoull(argv[2],0,10),hi=strtoull(argv[3],0,10); build(hi);
    vector<uint8_t> U(hi-lo,0);
    for(const Pr&p:pairs){ if(p.v+p.v>=hi) break; // q.v>=p.v... not needed for canonical, only a speedup bound (q>=pair with c>=b implies q.v>=2b^4>=...)
      u64 qlo=lo>p.v?lo-p.v:0, qhi=hi-p.v; // need q.v in [qlo,qhi)
      auto it=lower_bound(pairs.begin(),pairs.end(),qlo,[](const Pr&q,u64 v){return q.v<v;});
      for(;it!=pairs.end()&&it->v<qhi;++it) if(it->x>=p.y) U[p.v+it->v-lo]++; }
    u64 h[256]={0},distinct=0,entries=0; for(u64 i=0;i<hi-lo;i++){h[U[i]]++; if(U[i]){distinct++;entries+=U[i];}}
    printf("W [%llu,%llu) distinct=%llu entries=%llu hist:",lo,hi,distinct,entries); for(int u=1;u<256;u++)if(h[u])printf(" %d:%llu",u,h[u]); printf("\n"); return 0; }
  if(mode=="C"){
    build(~0ULL>>4 /*all*/); // all pairs with b<=1000
    unordered_map<u64,vector<pair<int,int>>> mp; for(auto&p:pairs) mp[p.v].push_back({p.x,p.y});
    FILE*f=fopen(argv[2],"r"); u64 n; unsigned u,o; long long bad=0,tot=0;
    while(fscanf(f,"%llu %u %u",&n,&u,&o)==3){ tot++; unsigned cnt=0;
      for(const Pr&p:pairs){ if(2*p.v>n)break; auto it=mp.find(n-p.v); if(it==mp.end())continue; for(auto&q:it->second) if(q.first>=p.y) cnt++; }
      if(cnt!=u){bad++; if(bad<10)printf("MISMATCH n=%llu A=%u B=%u\n",n,u,cnt);} }
    printf("C checked %lld candidates, mismatches %lld\n",tot,bad); return 0; }
}
