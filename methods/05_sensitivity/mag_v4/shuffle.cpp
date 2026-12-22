#include <algorithm>
#include <array>
#include <unordered_map>
#include <vector>
#include <random>
#include <cassert>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <cstdint>
#include <omp.h>
using namespace std;
using U=uint32_t;using Key=unsigned __int128;using V=uint64_t;
using R=array<int,20>;
struct Bag{
 int id,g,expected,nobs;vector<int> names;
};
struct Res{
 int n_co,n_hit,B,nrot,nfam,nd,nclasses,nsecond;
};
int main(int argc,char**argv){
 assert(argc==6);
 ifstream mat(argv[1]),group(argv[2]),types(argv[3]);assert(mat&&group&&types);
 vector<R> A(1);
 int id;
 while(mat>>id){assert(id==int(A.size()));R x;for(int&v:x)mat>>v;A.push_back(x);}
 int tid,g,y,m;unordered_map<V,vector<int>> inv;
 auto ix=[](int cl,int u){return (V(cl)<<32)+abs(u);};
 while(group>>id>>tid>>g>>y>>m)if(y){
  R z=A[id];for(int &x:z)x=abs(x);
  sort(z.begin(),z.end());int last=0;for(int f:z)if(f!=last){last=f;inv[ix(g,f)].push_back(id);}
 }
 int n,co,expected;vector<Bag> bags;
 while(types>>id>>g>>co>>expected>>n){
  Bag b={id,g,expected,co,{}};
  for(int j=0;j<n;j++){int f;types>>f;b.names.push_back(f);}
  assert(types&&n>=2&&n<=20);bags.push_back(b);
 }
 vector<Res> results(bags.size());
 #pragma omp parallel for schedule(dynamic,32) num_threads(atoi(argv[5]))
 for(int ii=0;ii<int(bags.size());ii++){
  auto&b=bags[ii];int cl=b.g;
  const auto&v=b.names;int n=v.size();
  if(b.nobs<2){results[ii]={b.nobs,b.expected,0,0,0,0,0,0};continue;}
  int rare=v[0];for(int u:v)if(inv.at(ix(cl,u)).size()<inv.at(ix(cl,rare)).size())rare=u;
  vector<R> windows;
  int wanted[21]={};for(int x:v)wanted[lower_bound(v.begin(),v.end(),x)-v.begin()+1]++;
  for(int w:inv.at(ix(cl,rare))){
   int count[21]={};R a;
   for(int i=0;i<20;i++){
    int z=A[w][i],f=abs(z),k=lower_bound(v.begin(),v.end(),f)-v.begin()+1;
    if(k>n||v[k-1]!=f)k=0;
    a[i]=(z<0?32:0)|k;count[k]++;
   }
   bool pass=true;for(int i=1;i<=n;i++)if(count[i]<wanted[i])pass=false;
   if(pass)windows.push_back(a);
  }
  assert(int(windows.size())==b.nobs);
  vector<Key> layouts;layouts.reserve(windows.size()*2);
  mt19937_64 rng(20261216ULL+(V(b.id)<<17)+cl*871UL);
  auto draw=[&](int mode,int &distinct,int&second,int&nmax){
   layouts.clear();
   for(const auto&z:windows){
    R a=z;
    if(mode==1){int h=uniform_int_distribution<int>(0,19)(rng);rotate(a.begin(),a.begin()+h,a.end());}
    if(mode==2){
     shuffle(a.begin(),a.end(),rng);
     for(int i=0;i<20;i++)a[i]=(a[i]&31)|(z[i]&32);
    }
    if(n==2){
     bool same=v[0]==v[1];
     for(int i=0;i<19;i++)if(a[i]&31)for(int j=i+1;j<20;j++)if((a[j]&31)&&(((a[i]&31)==(a[j]&31))==same))
      layouts.push_back((Key(a[i])<<(i*6))|(Key(a[j])<<(j*6)));
    }else{
     for(int i=max(0,10-n);i<=min(10,20-n);i++){
      Key code=0;int seen[21]={};bool accepted=true;
      for(int j=i;j<i+n;j++){
       int k=a[j]&31;if(!k||++seen[k]>wanted[k]){accepted=false;break;}
       code|=Key(a[j])<<(j*6);
      }
      if(accepted)layouts.push_back(code);
     }
    }
   }
   int mx=0;distinct=second=nmax=0;
   sort(layouts.begin(),layouts.end());
   for(int i=0,j;i<int(layouts.size());i=j){
    for(j=i+1;j<int(layouts.size())&&layouts[i]==layouts[j];j++);
    distinct++;
    if(j-i>mx){second=mx;mx=j-i;nmax=1;}
    else if(j-i==mx){second=mx;nmax++;}
    else second=max(second,j-i);
   }
   return mx;
  };
  int alt,sec,ntie;int observed=draw(0,alt,sec,ntie);
  assert(observed>=b.expected&&(observed==b.expected||observed<=1));
  int B=b.nobs>=5?9999:199;
  int r=0,s=0,dum,ds,tie;
  if(!observed)B=0;
  for(int j=0;j<B;j++){
   if(draw(1,dum,ds,tie)>=observed)r++;
   if(draw(2,dum,ds,tie)>=observed)s++;
  }
  results[ii]={int(windows.size()),observed,B,r,s,alt,ntie,sec};
 }
 FILE*out=fopen(argv[4],"w");assert(out);
 fprintf(out,"bid\tmembers_t\tmax_frequency\tB\trotation_exceed\tlabel_exceed\tn_variants\tmodal_ties\tsecond_frequency\n");
 for(int i=0;i<int(bags.size());i++){
  auto&z=results[i];fprintf(out,"%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\n",bags[i].id,z.n_co,z.n_hit,z.B,z.nrot,z.nfam,z.nd,z.nclasses,z.nsecond);
 }
 assert(!fclose(out));cerr<<bags.size()<<" class-by-multiset maxima tested"<<endl;
}
