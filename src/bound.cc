// Numerical check of the length theorem: tree length for any placement, any election, any live subset, any position error.
// output: placement,n,seed,dead,eps,elect,hphc,worst,random,mst   (all divided by L sqrt(n); L=1; mst is exact Euclidean MST of live nodes)
#include "hphc.hpp"
#include <cstdio>
#include <cstring>
using namespace hphc; typedef std::pair<double,double> pt; static double D(const pt&a,const pt&b){return std::hypot(a.first-b.first,a.second-b.second);}
int main(int c,char**v){ std::string pl=v[1]; int n=atoi(v[2]); int seed=atoi(v[3]); double dead=atof(v[4]),eps=atof(v[5]); /* eps: maximum error, in units of L/sqrt(n) */
  std::mt19937_64 g(seed*1000003ull+n); std::uniform_real_distribution<double> U(0,1); std::normal_distribution<double> Z; vector<pt> p(n),q(n); auto cl=[](double x){return std::clamp(x,0.0,1.0);};
  if(pl=="uniform")for(auto&a:p)a={U(g),U(g)}; else if(pl=="cluster"){ vector<pt> k(8);for(auto&a:k)a={U(g),U(g)}; for(auto&a:p){auto&h=k[g()%8];a={cl(h.first+.03*Z(g)),cl(h.second+.03*Z(g))};} }
  else if(pl=="grid"){int s=std::ceil(std::sqrt(n));for(int i=0;i<n;i++)p[i]={(i%s+.5)/s,(i/s+.5)/s};} else for(auto&a:p){double t=U(g);a={t,t};}
  double e=eps/std::sqrt((double)n); for(int i=0;i<n;i++){double r=e*std::sqrt(U(g)),t=6.283185307*U(g); q[i]={cl(p[i].first+r*std::cos(t)),cl(p[i].second+r*std::sin(t))};}
  const int O=1<<15; vector<std::pair<uint32_t,int>> h; for(int i=0;i<n;i++)h.push_back({hilbert(O,std::min(O-1.,q[i].first*O),std::min(O-1.,q[i].second*O)),i}); std::sort(h.begin(),h.end());
  int d=0;while((1<<d)<n)d++; vector<char> al(n,1); for(int i=0;i<n;i++)al[i]=U(g)>=dead; vector<int> at(1<<d,-1),rn(1<<d,-1),sh(n); for(int i=0;i<n;i++)at[i]=h[i].second; std::iota(sh.begin(),sh.end(),0);std::shuffle(sh.begin(),sh.end(),g);for(int i=0;i<n;i++)rn[i]=sh[i];
  auto tree=[&](const vector<int>&a){ vector<int> L(1<<d,-1); for(int i=0;i<(1<<d);i++)if(a[i]>=0&&al[a[i]])L[i]=a[i]; double s=0; for(int b=0;b<d;b++)for(int k=0;k<(1<<(d-b-1));k++){int x=L[2*k],y=L[2*k+1]; if(x>=0&&y>=0){s+=D(p[x],p[y]);L[k]=(g()&1)?x:y;}else L[k]=x<0?y:x;} return s; };
  // worst: every merge charged the largest distance between live nodes of its two halves, an upper bound over all elections
  double w=0; if(n<=4096)for(int b=0;b<d;b++)for(int k=0;k<(1<<(d-b-1));k++){double m=0;int s=1<<b,o=k*2*s;for(int i=o;i<o+s;i++)if(at[i]>=0&&al[at[i]])for(int j=o+s;j<o+2*s;j++)if(at[j]>=0&&al[at[j]])m=std::max(m,D(p[at[i]],p[at[j]]));w+=m;}
  vector<int> a;for(int i=0;i<n;i++)if(al[i])a.push_back(i); double T=0; vector<double> k(n,1e9);vector<char> in(n,0);int u=a[0];in[u]=1; for(size_t t=1;t<a.size();t++){int z=-1;for(int i:a)if(!in[i]){k[i]=std::min(k[i],D(p[u],p[i]));if(z<0||k[i]<k[z])z=i;}T+=k[z];in[z]=1;u=z;}
  double f=1/std::sqrt((double)n); printf("%s,%d,%d,%g,%g,%.5f,%.5f,%.5f,%.5f\n",pl.c_str(),n,seed,dead,eps,tree(at)*f,w*f,tree(rn)*f,T*f); }
