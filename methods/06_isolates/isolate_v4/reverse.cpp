#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <unordered_map>
#include <vector>
#include <array>
#include <iostream>
using namespace std;
using K=uint64_t;
struct gene { int32_t oid,rid,ord,strand,fid,flags,flank,quality; };
struct match { int32_t oid,pid,mask; int8_t mode,dl,dr; uint8_t flags; };
static_assert(sizeof(match)==16 && sizeof(gene)==32);
struct layout {int pid,mask;};
struct node {array<layout,3> end{};};
struct FixedOffsets {int pid,i,j;};
unordered_map<K,int> links,one,two;
unordered_map<K,vector<FixedOffsets>> fix;
vector<node> trie(1);
int A[20],here,mode; bool qa=false,across=false; long hits=0;
inline K enc(int i){return (K(i+9000000));}
inline K code(int i,int j,int kind){return ((K(kind)<<50)|(enc(i)<<25)|enc(j));}
inline K jump(int v,int x,int s){return (K(v)<<26)|(K(s)<<25)|enc(x);}
inline int at(int k){return k-(k<10?10:9);}
void load(const char* file){
 links.reserve(1400000);two.reserve(460000);one.reserve(35000);fix.reserve(80000);
 ifstream f(file);assert(f.good());int p,k,n,mask;
 while(f>>p>>k>>n>>mask){
  int t[20],x[20],l=0;
  for(int i=0;i<n;++i){f>>x[i]>>t[i];assert(x[i]&&abs(x[i])<=10&&t[i]&&abs(t[i])<9000000);l+=x[i]<0;}
  assert(n==__builtin_popcount(mask)&&k>=1&&k<=9);
  if(k<=2){K c=code(k==1?abs(t[0]):t[0],k==1?0:x[0],k);assert(one.emplace(c,p).second);}
  else if(k==3)fix[code(t[0],t[1],l)].push_back({p,x[0],x[1]});
  else if(k>=5&&k<=7){
   int a=t[0],b=t[1];if(k<7){a=abs(a);b=abs(b);} if(k==5&&a>b)swap(a,b);
   assert(two.emplace(code(a,b,4*k+(k==5?0:l)),p).second);
  }else{
   int v=0;
   for(int j=0;j<n;j++){
    int a=j<l?l-1-j:j;K key=jump(v,t[a],j>=l);
    auto z=links.emplace(key,int(trie.size()));if(z.second)trie.push_back({});
    v=z.first->second;
   }
   int z=k==4?0:k-7;assert(!trie[v].end[z].pid);trie[v].end[z]={p,mask};
  }
 }
 cerr<<"index "<<one.size()<<" "<<two.size()<<" "<<fix.size()<<" "<<trie.size()<<endl;
}
inline int low(int m){return __builtin_ctz(unsigned(m));}
inline int high(int m){return 31-__builtin_clz(unsigned(m));}
int allowed=0;
struct tmpl{int v[20];};
struct morehit{match h;int wid,mask20;uint16_t ties;uint8_t support,quality;};
static_assert(sizeof(morehit)==28);
vector<tmpl> old;
unordered_map<int,pair<int,int>> rows;
vector<int> template_rows;
long long steps=0,both=0,original=0;
int F[20],Q[20];
void init(){
 FILE*f=fopen("scanner/contexts.bin","rb"); assert(f);int w,p;tmpl t;
 while(fread(&w,4,1,f)){assert(fread(&t,4,20,f)==20);if(w>=int(old.size()))old.resize(w+1);old[w]=t;}fclose(f);
 f=fopen("scanner/templates.bin","rb");assert(f);rows.reserve(1200000);int last=0;
 while(fread(&p,4,1,f)){assert(fread(&w,4,1,f)==1);assert(w<int(old.size()));if(p!=last){rows[p].first=template_rows.size();last=p;}template_rows.push_back(w);rows[p].second=template_rows.size();}fclose(f);
 cerr<<"templates "<<old.size()<<" "<<template_rows.size()<<" "<<rows.size()<<endl;
}
// For any proposed slot require two distinct families, signed on opposite sides in the same stored target.
// Stronger support needs an additional same-template flank outside the proposed core.
inline void grade(int pid,int mask,int dl,int dr,bool exact,bool translated,int gaps,bool extra){
 int fl=exact+2*translated+(gaps<<2)+allowed;
 match h{here,pid,mask,int8_t(mode),int8_t(dl),int8_t(dr),uint8_t(fl)};
 int quality=2;
 for(int b=mask;b;b&=b-1)quality=min(quality,Q[low(b)]);
 if(!extra)original++;
 int x[20],l=0,n=0;
 for(int i=0;i<20;i++){
  if(!F[i])continue;
  int j=i-(i<10?dl:dr);if(j<0||j>=20||(i<10)!=(j<10))continue;
  x[n++]=i;l+=i<10;
 }
 int best=0,nmatch=0,wid=0,bestmask=0,support=0;
 auto it=rows.find(pid);
 if(l&&l<n&&it!=rows.end()){
  steps+=it->second.second-it->second.first;
  for(int t=it->second.first;t<it->second.second;t++){
   int w=template_rows[t],m=0;auto &r=old[w];
   for(int a=0;a<l;a++){int i=x[a];m|=int(F[i]==r.v[i-dl])<<i;}
   if(!m)continue;
   for(int a=l;a<n;a++){int i=x[a];m|=int(F[i]==r.v[i-dr])<<i;}
   if(!(m>>10)||!(m&mask))continue;
   int ff=abs(F[low(m)]),diverse=0;
   for(int b=m;b;b&=b-1)if(abs(F[low(b)])!=ff){diverse=1;break;}
   if(!diverse)continue;
   int count=__builtin_popcount(m);
   int s=1+int((m&mask)==mask)+int((m&mask)==mask&&(m&~mask)!=0);
   int score=100*s+count;
   if(score>best){best=score;wid=w;bestmask=m;support=s;nmatch=1;}
   else if(score==best)nmatch++;
  }
 }
 if(extra&&!best)return;
 both+=best!=0;
 morehit a{h,wid,bestmask,uint16_t(min(nmatch,65535)),uint8_t(support),uint8_t(quality+4*extra)};
 assert(fwrite(&a,sizeof(a),1,stdout)==1);hits++;
}

int ktype=0;
inline void emit(int pid,int mask,int dl=0,int dr=0,bool exact=true,bool translated=true,int gaps=0){
 bool extra=(mode!=1&&ktype)||(mode>=3&&!((mask&1023)&&(mask>>10)));
 grade(pid,mask,dl,dr,exact,translated,gaps,extra);
}
void go(int v,int L,int R,int mask,int in,int skipped,int n){
 if(n>=3){
  for(int k=in;k<3;k++){
   const layout &d=trie[v].end[k];if(!d.pid)continue;
   bool ok=d.pid>=100000000?mask==d.mask:skipped<=k;
   if(qa&&!ok)continue;
   int a=mask&1023,b=mask>>10,e=d.mask&1023,f=d.mask>>10,dl=0,dr=0;bool move=true;
   if(a){dl=high(a)-high(e);move=(a>>low(a))==(e>>low(e));}
   if(b){dr=low(b)-low(f);move=move&&((b>>low(b))==(f>>low(f)));}
   emit(d.pid,mask,dl,dr,ok,move,in);
  }
 }
 for(int side=0;side<2;side++){
  if(!side&&R)continue;
  int last=side?R:L;
  int mx=last?min(10,last+3-in):10;
  if(qa)mx=min(mx,last+3-skipped);
  for(int j=last+1;j<=mx;j++){
   int i=side?9+j:10-j;
   if(!A[i])continue;
   auto it=links.find(jump(v,A[i],side));if(it==links.end())continue;
   go(it->second,side?L:j,side?j:R,mask|(1<<i),in+(last?j-last-1:0),skipped+j-last-1,n+1);
  }
 }
}
void search(){
 int idx[20],n=0;
 for(int i=0;i<20;i++)if(A[i]){
  {ktype=1;
   auto a=one.find(code(abs(A[i]),0,1));if(a!=one.end())emit(a->second,1<<i);
   auto b=one.find(code(A[i],at(i),2));if(b!=one.end())emit(b->second,1<<i);
  }
  ktype=0;idx[n++]=i;
 }
 if(n<2)return;
 for(int a=0;a<n;++a)for(int b=a+1;b<n;++b){
  int i=idx[a],j=idx[b],x=A[i],y=A[j],u=abs(x),w=abs(y);
  int l=(i<10)+(j<10),m=(1<<i)|(1<<j);
  
  {ktype=1;
   auto f=two.find(code(min(u,w),max(u,w),20));if(f!=two.end())emit(f->second,m);
  }
  ktype=0;auto z=two.find(code(u,w,24+l));if(z!=two.end())emit(z->second,m);
  z=two.find(code(x,y,28+l));if(z!=two.end())emit(z->second,m);
  auto h=fix.find(code(x,y,l));if(h==fix.end())continue;
  for(auto d:h->second){
   int dx=at(i)-d.i,dy=at(j)-d.j;
   if(l!=1 && dx!=dy)continue;
   emit(d.pid,m,l?dx:0,l==2?0:dy,!dx&&!dy,true,0);
  }
 }
 if(n>=3)go(0,0,0,0,0,0,0);
}
void actual(vector<gene>&r){
 int N=int(r.size());if(!N)return;
 bool circle=r[0].flags&1;
 for(int j=0;j<N;++j){
  here=r[j].oid;assert(r[j].ord==j);
  for(mode=1;mode<=4;mode++){
   bool gap=mode>2;
   if(mode==2&&r[j].strand==0){}else if(mode==1&&!r[j].strand)continue;
   if(gap&&j==0&&!circle)continue;
   int dir=gap?(mode==3?1:-1):(r[j].strand?r[j].strand:1)*(mode==1?1:-1);
   int complete=!gap?N>=21:N>=20;bool unc=false,cross=false;int count=0;
   for(int i=0;i<20;i++){
    A[i]=F[i]=Q[i]=0;int delta=at(i)*dir;int k=j+delta-int(gap&&delta>0);
    if(k<0||k>=N){
     if(!circle||N<21){complete=false;continue;}
     k=(k+N)%N;cross=true;
    }
    if(r[k].flags&2)unc=true;
    F[i]=r[k].flank*dir*r[k].strand;Q[i]=r[k].quality;A[i]=r[k].fid*dir*r[k].strand;count+=A[i]!=0;
   }
   if(count<1)continue;
   allowed=(complete?16:0)|(unc?32:0)|(cross?64:0)|(!gap&&(r[j].flags&4)?128:0);
   search();
  }
 }
}
int main(int argc,char**argv){
 if(argc!=3){return 2;}
 init();load(argv[1]);qa=string(argv[2])=="qa";
 if(qa){int32_t buf[21];while(fread(buf,4,21,stdin)==21){here=buf[0];mode=1;allowed=16;copy(buf+1,buf+21,A);search();}}
 else{
  gene g;vector<gene>r;while(fread(&g,sizeof(g),1,stdin)==1){
   if(!r.empty()&&r.back().rid!=g.rid){actual(r);r.clear();}
   r.push_back(g);
  }
  actual(r);
 }
 cerr<<"compared "<<steps<<" both "<<both<<" original "<<original<<" embeddings "<<hits<<endl;
 return ferror(stdin)||ferror(stdout);
}
