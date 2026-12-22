// Fritz & Purvis' binary D on bifurcating, pruned marker trees.
// Simulate independent normal increments on branches rather than constructing a dense VCV.
// Input created by backbone.py. The raw simulation summaries are saved separately.
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <vector>
#include <string>
#include <cassert>
using namespace std;
struct Node{int a,b;double len,w;};
struct Contrast{
 vector<Node> v;vector<int> tip,internal;
 void setup(){
  vector<double> eff(v.size());
  for(int i=v.size()-1;i>=0;--i){
   auto &c=v[i];eff[i]=c.len;
   if(c.a<0){tip.push_back(i);continue;}
   internal.push_back(i);
   double x=eff[c.a],y=eff[c.b];assert(x>0&&y>0);
   c.w=y/(x+y);eff[i]+=x*y/(x+y);
  }
  reverse(tip.begin(),tip.end());
 }
 double change(const vector<int>& state)const{
  thread_local vector<double> value;
  value.resize(v.size());
  for(int j=0;j<(int)tip.size();++j)value[tip[j]]=state[j];
  double total=0;
  for(int i:internal){
   auto c=v[i];double a=value[c.a],b=value[c.b];
   total+=fabs(a-b);value[i]=b+(a-b)*c.w;
  }
  return total;
 }
};
int example(Contrast& t,int k){
 int me=t.v.size();t.v.push_back({-1,-1,1,0});
 if(k){int a=example(t,k-1), b=example(t,k-1);t.v[me].a=a;t.v[me].b=b;}
 return me;
}
int main(int argc,char**argv){
 Contrast tt;example(tt,4);tt.setup();
 assert(tt.change({1,1,1,1,1,1,1,1,0,0,0,0,0,0,0,0})==1.0);
 assert(tt.change({0,0,1,1,1,0,1,0,0,0,1,1,0,0,1,1})==5.0);
 assert(tt.change({1,0,1,1,0,0,1,0,0,0,1,1,1,0,0,1})==6.5);
 assert(tt.change({1,0,1,0,1,0,1,0,1,0,1,0,1,0,1,0})==8.0);
 assert(argc==4);
 int m,n,k;ifstream in(argv[1]);in>>m>>n>>k;assert(m==2*n-1);
 Contrast tr;tr.v.resize(m);
 for(auto& v:tr.v) in>>v.a>>v.b>>v.len;
 tr.setup();assert(int(tr.tip.size())==n);
 vector<string> names(k);for(auto &nm:names)in>>nm;
 vector<vector<int>> obs(k,vector<int>(n));
 for(int j=0;j<n;j++)for(int c=0;c<k;++c) in>>obs[c][j];
 vector<int> num(k);vector<double> act(k);
 for(int c=0;c<k;c++){
  num[c]=accumulate(obs[c].begin(),obs[c].end(),0);
  act[c]=tr.change(obs[c]);
 }
 int R=stoi(argv[3]);
 vector<vector<double>> ran(R,vector<double>(k)),bm=ran;
 #pragma omp parallel for schedule(static)
 for(int r=0;r<R;r++){
  mt19937_64 rng(2718281828ULL+r);
  normal_distribution<double> normal;
  vector<int> perm(n),rank(n),assign(n);
  iota(perm.begin(),perm.end(),0);rank=perm;
  shuffle(perm.begin(),perm.end(),rng);
  vector<double> path(m,0.);
  for(int i=0;i<m;++i){
   const Node& node=tr.v[i];
   if(node.a<0)continue;
   for(int j:{node.a,node.b})path[j]=path[i]+sqrt(tr.v[j].len)*normal(rng);
  }
  sort(rank.begin(),rank.end(),[&](int x,int y){return path[tr.tip[x]]<path[tr.tip[y]];});
  for(int c=0;c<k;c++)if(min(num[c],n-num[c])>=10){
   fill(assign.begin(),assign.end(),0);
   for(int j=0;j<num[c];j++)assign[perm[j]]=1;
   ran[r][c]=tr.change(assign);
   fill(assign.begin(),assign.end(),0);
   for(int j=0;j<num[c];j++)assign[rank[j]]=1;
   bm[r][c]=tr.change(assign);
  }
 }
 ofstream out(argv[2]);out<<setprecision(14)<<"trait\ttips\tcarriers\tobserved\treplicate\tpermuted\tBrownian\n";
 for(int c=0;c<k;c++)for(int r=0;r<R;r++){
  out<<names[c]<<'\t'<<n<<'\t'<<num[c]<<'\t'<<act[c]<<'\t'<<r+1;
  if(min(num[c],n-num[c])>=10)out<<'\t'<<ran[r][c]<<'\t'<<bm[r][c]<<'\n';
  else{out<<"\tNA\tNA\n";break;}
 }
}
