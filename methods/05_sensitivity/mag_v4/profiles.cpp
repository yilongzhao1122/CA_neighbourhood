#include <algorithm>
#include <numeric>
#include <fstream>
#include <iostream>
#include <cassert>
#include <vector>
#include <array>
#include <tuple>
#include <cstring>
#include <unordered_map>
#include <filesystem>
#include <cstdint>
using namespace std;
namespace fs=std::filesystem;
using U=uint32_t;
struct Role{int cid,tid,cls,magset,kept,m0,base,quality,primary;};
struct Hash{
 size_t operator()(vector<U>const&k)const{
 uint64_t h=12009987917ULL;
 for(auto x:k){h^=x;h*=0x9e3779b97f4a7c15ULL;h^=h>>29;}return h;
 }};
struct Hit{U w,mask;};
struct Pattern{U kind,rep,mask,nw,ne;};
struct Map{U pid,cls,eid,any_excl,only_excl;};
struct Meta{U cls,size,mags,target_all,pos_t,pos_b,pool_events,pool_mags,base_events,excluded_hits;};
template<class T>vector<T> readall(string path){
 U n=fs::file_size(path)/sizeof(T);
 vector<T>a(n);ifstream f(path,ios::binary);
 f.read((char*)a.data(),n*sizeof(T));assert(f);return a;
}
const U NG=25169;
int main(int argc,char**argv){
 assert(argc==4);
 string d="s3/resampling/",input=argv[1],out=argv[2];U NW=2174512;
 auto role=readall<Role>(d+"roles.bin");assert(role.size()==2138845);
 auto xm=readall<U>(d+"excluded.bin");assert(xm.size()==NW+1);
 vector<vector<U>> by(NW+1);
 for(U i=0;i<role.size();i++)if(role[i].quality&&role[i].cid>0)by[role[i].cid].push_back(i);
 ifstream fp(input+".p",ios::binary),fh(input+".h",ios::binary);assert(fp&&fh);
 ofstream keys(out+".map.tmp",ios::binary),support(out+".support.tmp",ios::binary),profiles(out+".meta.tmp",ios::binary);
 U pid=0,eid=0,nr=0,nk=0,stop=stoul(argv[3]);
 unordered_map<vector<U>,U,Hash> same;
 vector<U> val[9];Pattern p;
 while(fp.read((char*)&p,sizeof(p))&&(!stop||pid<stop)){
  pid++;if(pid%1000000==0)same.clear();
  U prev=0,exclude[9]={},clean[9]={},seen=0;
  bool hasBad=false,hasGood=false;
  auto finish = [&](){
   if(prev) for(U i:by[prev])if(i<NG&&role[i].primary){
    auto g=role[i].cls;exclude[g]+=hasBad;clean[g]+=hasBad&&!hasGood;
   }
   hasBad=hasGood=false;
  };
  for(U j=0;j<p.ne;j++){
   Hit h;fh.read((char*)&h,sizeof(h));assert(fh&&h.w>=prev);
   if(h.w!=prev)finish();
   if(h.mask&xm[h.w])hasBad=true;else hasGood=true;
   if(h.w==prev)continue;
   prev=h.w;
   for(U i:by[h.w]){
    auto&r=role[i];val[r.cls].push_back(i);seen|=1u<<r.cls;
    
   }
  }
  finish();while(seen){
   U g=__builtin_ctz(seen);seen&=seen-1;
   auto &s=val[g];
   sort(s.begin(),s.end(),[&](U a,U b){return tie(role[a].tid,a)<tie(role[b].tid,b);});
   U mags=0,t=0,pt=0,pb=0,pool=0,mg=0,base=0;int last=-1,prior=-1;
   for(auto i:s){
    auto&r=role[i];
    if(r.magset!=last){mags++;last=r.magset;}
    if(i<NG){t++;pt+=r.primary;}
    else if(r.primary){
     pb+=r.kept;pool+=r.base;
     if(r.base&&prior!=r.tid){mg++;prior=r.tid;}
    }
    if(i<NG||r.base)base++;
   }
   if(mags>=2){
    auto o=same.emplace(s,eid+1);
    if(o.second){
     eid++;Meta z={g,(U)s.size(),mags,t,pt,pb,pool,mg,base,0};profiles.write((char*)&z,sizeof(z));
     support.write((char*)s.data(),4*s.size());nr+=s.size();
    }
    Map k={pid,g,o.first->second,exclude[g],clean[g]};keys.write((char*)&k,sizeof(k));nk++;
   }
   s.clear();
  }
 }
 if(!stop)assert(fh.peek()==EOF);
 keys.close();support.close();profiles.close();assert(keys&&support&&profiles);
 for(string suffix:{"map","support","meta"})fs::rename(out+"."+suffix+".tmp",out+"."+suffix);
 cerr<<input<<" pid "<<pid<<" classes "<<nk<<" equivalence "<<eid<<" roles "<<nr<<endl;
 ofstream meta(out+".check");meta<<pid<<" "<<nk<<" "<<eid<<" "<<nr<<endl;meta.close();
 fs::rename(out+".check",out+".done");
}
