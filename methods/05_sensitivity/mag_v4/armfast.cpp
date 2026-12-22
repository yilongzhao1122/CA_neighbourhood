#include <zstd.h>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <cassert>
#include <algorithm>
#include <vector>
#include <array>
#include <fstream>
#include <filesystem>
#include <cstring>
#include <cmath>
#include <unordered_map>
#include <cstdint>
#include <omp.h>
using namespace std;
namespace fs=std::filesystem;
using U=uint32_t;using V=uint64_t;using B=uint8_t;
const int NG=25169,K[5]={1,3,5,10,20},NR=540,J=2700,P=4,L=10800,BLK=256;
struct Role{int cid,tid,cls,magset,kept,m0,base,quality,primary;};
struct Meta{U cls,size,mags,target_all,pos_t,pos_b,pool_events,pool_mags,base_events,reserved;};
struct Cell{U y,b,info,hits;double sd,ss;};
struct Sum{float lo,med,hi;B valid,zero,positive,negative,lowerpos,upperneg,present,two;};
static_assert(sizeof(Sum)==20&&sizeof(Cell)==32);
struct Unit{B m,y,b;};
constexpr int transform(int a,int k,int r){return (a*5+k)*30+r;}
int nt[9][L],nb[9][L];
vector<B>pick,m,expand;
vector<Role>role;
string folder="s3/resampling/";
template<typename T>vector<T> read(string path){
 ifstream f(path,ios::binary);assert(f);auto n=fs::file_size(path)/sizeof(T);
 vector<T>x(n);f.read((char*)x.data(),n*sizeof(T));assert(f);return x;
}
struct Codes{
 vector<Cell> stats;
 unordered_map<V,U> next;
 U direct[1024];
 Codes(){stats.reserve(12000);next.reserve(65536);stats.push_back({});memset(direct,0,sizeof(direct));}
 inline U add(U prev,int m0,int y,int b){
  U code=(m0<<5)|b|(y<<10);
  U ix=(m0-1)*42+y*21+b;
  if(!prev&&direct[ix])return direct[ix];
  V key=V(prev)<<12|code;
  if(prev){auto f=next.find(key);if(f!=next.end())return f->second;}
  U i=stats.size();double x=y-double(b)/m0;const auto s=stats[prev];
  stats.push_back({s.y+y,s.b+b,s.info+(y+b<=m0),s.hits+1,s.sd+x,s.ss+x*x});
  if(prev)next[key]=i;else direct[ix]=i;
  return i;
 }
};
void evaluate(Codes&code,U *state,Sum *summary,const U*ids,const Meta &meta){
 int cls=meta.cls;
 for(U z=0,w;z<meta.size;z=w){
  U id=ids[z];const auto&r=role[id];int tid=r.tid;bool y=id<NG;
  for(w=z+1;w<meta.size&&role[ids[w]].tid==tid;w++);
  if(r.primary==0){
   bool active=false;for(int j=0;j<NR&&!active;j++)active=expand[tid*NR+j];
   if(!active)continue;
  }
  auto rank0=z+y;int count=w-rank0;
  const B*q=count?&pick[(ids[rank0]-NG)*size_t(NR)]:nullptr;
  for(int j=0;j<NR;j++){
   int ar=j/30,rep=j%30,actual=m[tid*NR+j],common=min(actual,int(m[tid*NR+rep]));
   bool keep=expand[tid*NR+j];
   if(!actual||(!r.primary&&!keep))continue;
   int pos=count?q[j]:0;
   if(!y&&!pos&&count<=1)continue;
   int bins[5]={};
   if(count>1)for(U h=rank0;h<w;h++){
    int p=pick[(ids[h]-NG)*size_t(NR)+j];if(p)bins[(p>1)+(p>3)+(p>5)+(p>10)]++;
   }
   int b=0;
   for(int k=0;k<5;k++){
    if(count>1)b+=bins[k];else b=pos&&pos<=K[k];
    if(!y&&!b)continue;
    int mm=min(actual,K[k]);assert(b<=mm);
    int idx=transform(ar,k,rep);
    auto add=[&](int p){U&t=state[idx+p*J];t=code.add(t,mm,y,b);};
    if(r.primary){
     add(0);
     if(common>=K[k])add(1);
     if(common>=20)add(3);
    }
    if(keep)add(2);
   }
  }
 }
 for(int s=0;s<L;s+=30){
  Sum &a=summary[s/30];double vals[30];int zeros=0;
  for(int j=s;j<s+30;j++){
   int n=nt[cls][j];if(!n)continue;
   if(!state[j]){a.zero++;zeros++;continue;}
   const Cell &v=code.stats[state[j]];
   assert(v.y<=U(n)&&v.b<=U(nb[cls][j])&&v.hits<=U(n));
   double x=v.sd/n;vals[a.valid++]=x;
   a.zero+=!v.b;a.present++;a.two+=v.hits>=2;
   a.positive+=v.sd>1e-10;a.negative+=v.sd< -1e-10;
   if(n>=2){
    double z=v.sd*v.sd*(n-1)-3.841458820694*max(0.,n*v.ss-v.sd*v.sd);
    if(z>0){a.lowerpos+=x>0;a.upperneg+=x<0;}
   }
  }
  if(!a.valid){a.valid=zeros;continue;}
  while(zeros-->0)vals[a.valid++]=0.;
  int n=a.valid;sort(vals,vals+n);
  a.lo=100*vals[0];a.med=50*(vals[n/2]+vals[(n-1)/2]);a.hi=100*vals[n-1];
 }
}
void savepart(FILE*f,vector<char>&buf,const void*v,size_t n){
 buf.resize(ZSTD_compressBound(n));V num=ZSTD_compress(buf.data(),buf.size(),v,n,1);assert(!ZSTD_isError(num));
 assert(fwrite(&num,8,1,f)==1&&fwrite(buf.data(),1,num,f)==num);
}
int threadcount;
void process(string s,U stop){
 string d=folder+"support/"+s;string name=folder+"results/"+(s=="verify"?string("verify2"):s);
 if(fs::exists(name+".ok"))return;
 auto ms=read<Meta>(d+".meta");auto ids=read<U>(d+".support");
 if(stop)ms.resize(min(size_t(stop),ms.size()));
 FILE*f=fopen((name+".tmp").c_str(),"wb");assert(f);setvbuf(f,nullptr,_IOFBF,4*1024*1024);
 ofstream idx(name+".idx.tmp");idx<<"first_eid\tn\toffset\tbytes\tn_states\n";

 vector<V> of(ms.size()+1,0);
 for(U i=0;i<ms.size();i++)of[i+1]=of[i]+ms[i].size;
 V ofs=of.back(),cellcount=0;
 #pragma omp parallel num_threads(threadcount)
 {
 vector<U>state(BLK*L);vector<Sum>sums(BLK*L/30);vector<char>buf;
 #pragma omp for schedule(dynamic,1)
 for(int block=0;block<int(ms.size());block+=BLK){
  int dend=min(int(ms.size()),block+BLK);
  for(int i=block;i<dend;){
   Codes code;U rows=0;
   while(rows<BLK&&i+rows<dend&&code.stats.size()<1000000){
    auto&meta=ms[i+rows];
    auto state0=state.data()+rows*L;auto su=sums.data()+rows*(L/30);
    memset(state0,0,L*4);memset(su,0,(L/30)*sizeof(Sum));
    evaluate(code,state0,su,ids.data()+of[i+rows],meta);
    rows++;
   }
   auto zip=[&](const void*v,size_t size){
    vector<char> z(ZSTD_compressBound(size));size_t n=ZSTD_compress(z.data(),z.size(),v,size,1);assert(!ZSTD_isError(n));z.resize(n);return z;
   };
   auto r=zip(code.stats.data(),code.stats.size()*sizeof(Cell));
   auto u=zip(state.data(),rows*L*4);
   auto t=zip(sums.data(),rows*(L/30)*sizeof(Sum));
   #pragma omp critical(bytes)
   {
    auto start=ftello(f);
    auto wr=[&](const vector<char>&x){
     V num=x.size();assert(fwrite(&num,8,1,f)==1&&fwrite(x.data(),1,num,f)==num);
    };
    wr(r);wr(u);wr(t);
    idx<<i+1<<"\t"<<rows<<"\t"<<start<<"\t"<<ftello(f)-start<<"\t"<<code.stats.size()<<"\n";
    cellcount+=V(rows)*L;
   }
   i+=rows;
  }
 }
 }
 assert(!fclose(f));idx.close();assert(idx);
 assert(stop||ofs==ids.size());
 fs::rename(name+".tmp",name+".zst");fs::rename(name+".idx.tmp",name+".idx.tsv");
 ofstream ok(name+".tmp");ok<<ms.size()<<" "<<cellcount<<" "<<fs::file_size(name+".zst")<<endl;ok.close();fs::rename(name+".tmp",name+".ok");
 #pragma omp critical
 {cerr<<s<<" profiles "<<ms.size()<<" cells "<<cellcount<<" bytes "<<fs::file_size(name+".zst")<<endl;}
}
int main(int argc,char**argv){
 assert(argc>=4);int threads=atoi(argv[1]);U stop=atoi(argv[2]);
 role=read<Role>(folder+"roles.bin");m=read<B>(folder+"m.bin");expand=read<B>(folder+"expanded.bin");pick=read<B>(folder+"pick.bin");
 assert(m.size()==NG*NR&&expand.size()==NG*NR&&pick.size()==2113676ULL*NR);
 ifstream den(folder+"denominators.tsv");string l;getline(den,l);int panel,cls,arm,rep,k,n,b,full,ct=0;
 while(den>>panel>>cls>>arm>>rep>>k>>n>>b>>full){
  int j=transform(arm,find(K,K+5,k)-K,rep-1)+panel*J;
  nt[cls][j]=n;nb[cls][j]=b;ct++;
 }
 assert(ct==9*L);
 threadcount=threads;
 for(int i=3;i<argc;i++)process(argv[i],stop);
}
