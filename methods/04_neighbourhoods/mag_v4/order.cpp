#include <vector>
#include <algorithm>
#include <cstdio>
#include <iostream>
#include <array>
#include <unordered_map>
#include <map>
#include <fstream>
#include <cassert>
#include <cstdint>
using namespace std;
using U=uint32_t;using V=uint64_t;
struct W{int wid,tid,cl,y,m;};
struct G{int t=0,m=0,y=0,b=0;};
int main(int argc,char**argv){
 assert(argc==5);ifstream mat(argv[1]),group(argv[2]),pat(argv[3]);FILE*o=fopen(argv[4],"w");assert(o&&mat&&group&&pat);
 fprintf(o,"pid\tcls\tmask\tn_partners\tco_t\tco_b\tordered_t\tordered_b\tdirected_t\tdirected_b\tfixed_t\tfixed_b\tjoint_groups\tjoint_background\tjoint_t_pos\tjoint_b_pos\tsd\tss\tinfo\tobs\thist\n");
 vector<array<int,20>> a(1);int id;
 while(mat>>id){
  array<int,20>x;assert(id==int(a.size()));
  for(auto &v:x){mat>>v;assert(mat);}
  a.push_back(x);
 }
 vector<W>w;unordered_map<V,vector<int>> post;
 auto fid=[](int f,int c)->V{return (V(c)<<32)+abs(f);};
 W r;
 while(group>>r.wid>>r.tid>>r.cl>>r.y>>r.m){
  int n=w.size();w.push_back(r);auto x=a[r.wid];for(auto&v:x){assert(v);v=abs(v);}
  sort(x.begin(),x.end());int last=0;
  for(int u:x)if(u!=last){post[fid(u,r.cl)].push_back(n);last=u;}
 }
 U mask,pid;int cl,rep,expectedt,expectedb;
 long long rows=0,work=0;
 while(pat>>pid>>cl>>rep>>mask>>expectedt>>expectedb){
  vector<int> tokens,sites;
  vector<pair<int,int>> bag;
  int nleft=0;
  for(int i=0;i<20;i++)if(mask&(1u<<i)){
   int v=a[rep][i];assert(v);tokens.push_back(v);sites.push_back(i);
   if(i<10)nleft++;
   auto it=find_if(bag.begin(),bag.end(),[&](auto&e){return e.first==abs(v);});
   if(it==bag.end())bag.push_back({abs(v),1});else it->second++;
  }
  assert(tokens.size()>=2);
  sort(bag.begin(),bag.end(),[&](auto&x,auto&y){return post.at(fid(x.first,cl)).size()<post.at(fid(y.first,cl)).size();});
  map<int,G> counts;
  int n[4][2]={};
  const vector<int>&members=post.at(fid(bag[0].first,cl));work+=members.size();
  for(int ref:members){
   auto&u=w[ref];auto&v=a[u.wid];int target=u.y;
   bool found=true;
   for(auto &[f,num]:bag){
    int count=0;for(auto x:v)count+=abs(x)==f;
    if(count<num){found=false;break;}
   }
   if(!found)continue;
   n[0][target]++;
   auto pass=[&](bool signed_token){
    int j=0;
    for(int i=0;i<int(tokens.size());i++){
     if(i==nleft)j=10;
     int high=i<nleft?10:20;
     while(j<high&&(signed_token?v[j]!=tokens[i]:abs(v[j])!=abs(tokens[i])))j++;
     if(j==high)return false;j++;
    }
    return true;
   };
   bool order=pass(false),direction=order&&pass(true),exact=direction;
   if(direction)for(int i=0;i<int(sites.size());i++)if(v[sites[i]]!=tokens[i]){exact=false;break;}
   n[1][target]+=order;n[2][target]+=direction;n[3][target]+=exact;
   auto &q=counts[u.tid];q.t+=target;q.m+=!target;q.y+=target&&exact;q.b+=!target&&exact;
  }
  assert(expectedt==n[3][1]&&expectedb==n[3][0]);
  int groups=0,bg=0,yt=0,yb=0,obs=0;double sd=0,ss=0;
  vector<int>codes;
  for(auto&p:counts){
   G g=p.second;if(!g.t||!g.m)continue;
   groups++;bg+=g.m;yt+=g.y;yb+=g.b;
   double diff=g.y-double(g.b)/g.m;sd+=diff;ss+=diff*diff;
   int k=g.y+g.b;if(k&&k<=g.m){codes.push_back(100*g.m+k);obs+=g.y;}
  }
  fprintf(o,"%u\t%d\t%u\t%d",pid,cl,mask,int(tokens.size()));
  for(auto&r:n)fprintf(o,"\t%d\t%d",r[1],r[0]);
  fprintf(o,"\t%d\t%d\t%d\t%d\t%.17g\t%.17g\t%zu\t%d\tx",groups,bg,yt,yb,sd,ss,codes.size(),obs);
  sort(codes.begin(),codes.end());
  for(int i=0;i<int(codes.size());i++)fprintf(o,"%s%d",i?",":"",codes[i]);fprintf(o,"\n");
  rows++;
 }
 assert(!ferror(o)&&!fclose(o));cerr<<rows<<" hypotheses, comparisons "<<work<<endl;
}
