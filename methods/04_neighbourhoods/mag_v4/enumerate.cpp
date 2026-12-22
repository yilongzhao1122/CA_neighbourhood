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
uint64_t mid=0,nobs=0,counts[16]={},occ[16]={};
FILE *mot,*hits;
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
 fprintf(mot,"%llu\t%d\t%u\t%u\t%u\t%u\n",(unsigned long long)mid,kind,rep.w,rep.mask,n,k);
 for(auto h:v)if(lim<0||gaps(h.mask)<=lim)fprintf(hits,"%llu\t%u\t%u\n",(unsigned long long)mid,h.w,h.mask);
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
int main(int argc,char**argv){
 assert(argc==3);
 string root=argv[2];ifstream f(argv[1]);assert(f);
 A.push_back({});int id;
 while(f>>id){assert(id==int(A.size()));Window z;for(int&x:z){f>>x;assert(f&&abs(x)<500000000);}A.push_back(z);}
 mot=fopen((root+".patterns.tsv").c_str(),"w");hits=fopen((root+".hits.tsv").c_str(),"w");assert(mot&&hits&&A.size()>1);
 fprintf(mot,"pid\tkind\trep\tmask\tn_windows\tn_embeddings\n");
 fprintf(hits,"pid\twid\tmask\n");
 vector<Two> z;
 for(int kind:{1,2,3,5,6,7}){
  int buckets=kind==1?1:kind==2?20:kind==3?190:kind==5?1:3;
  if(kind<=3){
   if(kind==1){
    for(U w=1;w<A.size();w++)for(int i=0;i<20;i++)if(A[w][i])z.push_back({abs(A[w][i]),0,w,1u<<i});
    grouped(kind,z);
   }else for(int i=0;i<20;i++)for(int j=i+(kind==3);j<(kind==2?i+1:20);j++){
    for(U w=1;w<A.size();w++)if(A[w][i]&&A[w][j])z.push_back({A[w][i],A[w][j],w,(1u<<i)|(1u<<j)});
    grouped(kind,z);
   }
  }else{
   // Compact sorted batches split by first family. No hashing of scientific keys.
   int M=max(1,int(A.size()/115000));
   for(int b=0;b<buckets;b++)for(int t=0;t<M;t++){
    for(U w=1;w<A.size();w++){
     auto &a=A[w];
     for(int i=0;i<19;i++)if(a[i]&&(kind==5||(b==2)==(i>=10))){
      if(kind!=5&&abs(a[i])%M!=t)continue;
      for(int j=i+1;j<20;j++)if(a[j]&&(kind==5||b==((i>=10)+(j>=10)))){
       int u=a[i],v=a[j];
       if(kind!=7){u=abs(u);v=abs(v);}
       if(kind==5){if(u>v)swap(u,v);if(u%M!=t)continue;}
       z.push_back({u,v,w,(1u<<i)|(1u<<j)});
      }
     }
    }
    grouped(kind,z);
   }
  }
  cerr<<"kind "<<kind<<" patterns "<<counts[kind]<<" embeddings "<<occ[kind]<<endl;
 }
 vector<Two>().swap(z);
 vector<Hit> rootdb;
 for(U w=1;w<A.size();w++)rootdb.push_back({w,0});
 extend(rootdb,0,0);
 for(int kind:{4,8,9})cerr<<"kind "<<kind<<" patterns "<<counts[kind]<<" embeddings "<<occ[kind]<<endl;
 assert(!ferror(mot)&&!ferror(hits));assert(!fclose(mot));assert(!fclose(hits));
 cerr<<A.size()-1<<" windows "<<mid<<" explicit patterns "<<nobs<<" embeddings"<<endl;
}
