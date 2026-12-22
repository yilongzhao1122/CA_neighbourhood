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
