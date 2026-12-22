#include <algorithm>
#include <array>
#include <tuple>
#include <cstdint>
#include <cassert>
#include <fstream>
#include <iostream>
#include <vector>
#include <string>
#include <cstdio>
using namespace std;
using U=uint32_t;
using Window=array<int,20>;
struct Hit{U w,mask;};
struct Two{int u,v; U w,mask;};
struct Ext{int x;Hit hit;};
vector<Window>A;
thread_local int part=0,total=1;
thread_local uint64_t mid=0,nobs=0,counts[16]={},occ[16]={};
thread_local FILE *mot,*hits;
int bits(U x){return __builtin_popcount(x);}
int L(U x){return !(x&1023)?0:10-__builtin_ctz(x&1023);}
int R(U x){return !(x>>10)?0:22-__builtin_clz(x);}
int gaps(U x){return L(x)+R(x)-bits(x);}
void output(int kind,int lim,const vector<Hit>&v){
 U prev=0,n=0,k=0;Hit rep={0,0};
 for(auto h:v)if(lim<0||gaps(h.mask)<=lim){if(h.w!=prev){prev=h.w;++n;}if(!k)rep=h;++k;}
 if(n<2&&kind!=1&&kind!=2)return;
 if(!k)return;
 ++mid;counts[kind]++;occ[kind]+=k;
 U m[5]={(U)kind,rep.w,rep.mask,n,k};
 assert(fwrite(m,sizeof(U),5,mot)==5);
 for(auto h:v)if(lim<0||gaps(h.mask)<=lim)assert(fwrite(&h,sizeof(h),1,hits)==1);
 nobs+=k;
}
// Recursive projected databases. Start next to position zero and extend outwards.
// Process all left tokens first. Every embedding has exactly one expansion path.
void extend(const vector<Hit>&v,int l,int r){
 int k=l+r;
 if(k>=3){output(4,0,v);output(8,1,v);output(9,2,v);}
 for(int side=0;side<2;side++){
  if((side==0&&(r||l==10))||(side==1&&r==10))continue;
  vector<Ext> z;z.reserve(v.size()*2);
  for(auto h:v){
   int lo=L(h.mask),hi=R(h.mask),first=(side?hi:lo)+1,budget=2-(lo+hi-k);
   for(int i=first;i<=10&&i<=first+budget;i++){
    int j=side?9+i:10-i,t=A[h.w][j];
    if(!t)break;
    if(!k&&abs(t)%total!=part)continue;
    z.push_back({t,{h.w,h.mask|(1u<<j)}});
   }
  }
  sort(z.begin(),z.end(),[](const Ext&a,const Ext&b){return tie(a.x,a.hit.w,a.hit.mask)<tie(b.x,b.hit.w,b.hit.mask);});
  vector<Hit>child;
  for(size_t i=0,j;i<z.size();i=j){
   for(j=i+1;j<z.size()&&z[j].x==z[i].x;j++);
   if(z[i].hit.w==z[j-1].hit.w)continue;
   child.clear();for(auto b=i;b<j;b++)child.push_back(z[b].hit);
   extend(child,l+(side==0),r+(side==1));
  }
 }
}
void grouped(int kind,vector<Two>&v){
 sort(v.begin(),v.end(),[](const Two&a,const Two&b){return tie(a.u,a.v,a.w,a.mask)<tie(b.u,b.v,b.w,b.mask);});
 vector<Hit> group;
 for(size_t i=0,j;i<v.size();i=j){
  for(j=i+1;j<v.size()&&v[j].u==v[i].u&&v[j].v==v[i].v;j++);
  if(kind>2&&v[i].w==v[j-1].w)continue;
  group.clear();
  for(auto b=i;b<j;b++)group.push_back({v[b].w,v[b].mask});
  output(kind,-1,group);
 }
 v.clear();
}

#include <omp.h>
#include <filesystem>
namespace fs=std::filesystem;
void work(string root,int kind,int task,int np){
 string id=root+"/k"+to_string(kind)+"_"+to_string(task);
 if(fs::exists(id+".done"))return;
 part=task;total=np;mid=nobs=0;
 mot=fopen((id+".p.tmp").c_str(),"wb");hits=fopen((id+".h.tmp").c_str(),"wb");assert(mot&&hits);
 setvbuf(mot,nullptr,_IOFBF,1024*1024);setvbuf(hits,nullptr,_IOFBF,1024*1024);
 vector<Two> z;
 if(kind==1){
  z.reserve(A.size()*20);
  for(U w=1;w<A.size();w++)for(int i=0;i<20;i++)if(A[w][i])z.push_back({abs(A[w][i]),0,w,1u<<i});
  grouped(1,z);
 }else if(kind<=3){
  z.reserve(A.size());int offset=0;
  for(int i=0;i<20;i++)for(int j=i+(kind==3);j<(kind==2?i+1:20);j++){
   if(offset++%np!=task)continue;
   for(U w=1;w<A.size();w++)if(A[w][i]&&A[w][j])z.push_back({A[w][i],A[w][j],w,(1u<<i)|(1u<<j)});
   grouped(kind,z);
  }
 }else if(kind==4){
  vector<Hit> rootdb;rootdb.reserve(A.size());
  for(U w=1;w<A.size();w++)rootdb.push_back({w,0});
  extend(rootdb,0,0);
 }else{
  z.reserve(A.size()*(200/np+2));
  for(int b=0;b<(kind==5?1:3);b++){
   for(U w=1;w<A.size();w++){
    auto &a=A[w];
    for(int i=0;i<19;i++)if(a[i]&&(kind==5||(b==2)==(i>=10))){
     if(kind!=5&&abs(a[i])%np!=task)continue;
     for(int j=i+1;j<20;j++)if(a[j]&&(kind==5||b==((i>=10)+(j>=10)))){
      int u=a[i],v=a[j];if(kind!=7){u=abs(u);v=abs(v);}
      if(kind==5){if(u>v)swap(u,v);if(u%np!=task)continue;}
      z.push_back({u,v,w,(1u<<i)|(1u<<j)});
     }
    }
   }
   grouped(kind,z);
  }
 }
 assert(!ferror(mot)&&!ferror(hits));assert(!fclose(mot));assert(!fclose(hits));
 fs::rename(id+".p.tmp",id+".p");fs::rename(id+".h.tmp",id+".h");
 assert(fs::file_size(id+".p")==mid*20&&fs::file_size(id+".h")==nobs*8);
 {ofstream out(id+".check");out<<mid<<" "<<nobs<<endl;assert(out);}
 fs::rename(id+".check",id+".done");
 #pragma omp critical
 {cerr<<id<<" "<<mid<<" "<<nobs<<endl;}
}
int main(int argc,char**argv){
 assert(argc==4);string root=argv[2];
 ifstream f(argv[1],ios::binary);assert(f);
 auto n=fs::file_size(argv[1])/80;A.resize(n+1);
 f.read((char*)&A[1],n*80);assert(f&&fs::file_size(argv[1])==n*80);
 vector<tuple<int,int,int>> q;
 for(auto [k,s]:vector<pair<int,int>>{{1,1},{2,2},{3,10},{5,12},{6,8},{7,8},{4,16}})
  for(int j=0;j<s;j++)q.emplace_back(k,j,s);
 #pragma omp parallel for schedule(dynamic,1) num_threads(atoi(argv[3]))
 for(int i=0;i<(int)q.size();i++){auto [k,j,s]=q[i];work(root,k,j,s);}
}
