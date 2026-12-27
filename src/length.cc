// Tree length of HPHC and of the hypercube of Chuang et al. (JISE 2007) on the same layouts, n a power of two.
// output: placement,n,seed,hphc_elect,hphc_worst,chuang_elect,chuang_worst,chuang_binomial (divided by L sqrt(n)); elect: random leaders, worst: upper bound over all leaders,
// binomial: Chuang's own rule, one head whose label fixes the tree, mean over heads.  "labels" as 4th argument prints the labels instead.
#include "hphc.hpp"
#include <cstdio>
using namespace hphc; typedef std::pair<double,double> pt; static double D(const pt&a,const pt&b){return std::hypot(a.first-b.first,a.second-b.second);}
int main(int c,char**v){ std::string pl=v[1]; int n=atoi(v[2]),seed=atoi(v[3]); std::mt19937_64 g(seed*1000003ull+n); std::uniform_real_distribution<double> U(0,1); std::normal_distribution<double> Z; vector<pt> p(n); auto cl=[](double x){return std::clamp(x,0.0,1.0);};
  if(pl=="uniform")for(auto&a:p)a={U(g),U(g)}; else if(pl=="cluster"){ vector<pt> k(8);for(auto&a:k)a={U(g),U(g)}; for(auto&a:p){auto&h=k[g()%8];a={cl(h.first+.03*Z(g)),cl(h.second+.03*Z(g))};} } else for(auto&a:p){double t=U(g);a={t,t};}
  const int O=1<<15; vector<std::pair<uint32_t,int>> h; for(int i=0;i<n;i++)h.push_back({hilbert(O,std::min(O-1.,p[i].first*O),std::min(O-1.,p[i].second*O)),i}); std::sort(h.begin(),h.end()); vector<int> A; for(auto&x:h)A.push_back(x.second);
  vector<vector<int>> C; for(int i=0;i<n;i++)C.push_back({i}); int d; vector<int> B=Chuang::cube(C,d,[&](int a,int b){double q=D(p[a],p[b]);return q*q;});
  if(c>4){ for(auto&a:p)printf("%.17g %.17g\n",a.first,a.second); for(int x:B)printf("%d ",x); puts(""); return 0; }
  auto el=[&](const vector<int>&a){ double s=0; for(int t=0;t<20;t++){ vector<int> L=a; for(int b=0;b<d;b++)for(int k=0;k<(n>>(b+1));k++){s+=D(p[L[2*k]],p[L[2*k+1]]);L[k]=(g()&1)?L[2*k]:L[2*k+1];} } return s/20; };
  auto wo=[&](const vector<int>&a){ double w=0; for(int s=1;s<n;s*=2)for(int o=0;o<n;o+=2*s){double m=0; for(int i=o;i<o+s;i++)for(int j=o+s;j<o+2*s;j++)m=std::max(m,D(p[a[i]],p[a[j]])); w+=m;} return w; };
  double bi=0; for(int k=0;k<d;k++)for(int u=0;u<n;u++)bi+=D(p[B[u]],p[B[u^(1<<k)]])/(2<<k); // link of dimension k used by a share 2^-(k+1) of labels in each direction
  double f=1/std::sqrt((double)n); printf("%s,%d,%d,%.5f,%.5f,%.5f,%.5f,%.5f\n",pl.c_str(),n,seed,el(A)*f,wo(A)*f,el(B)*f,wo(B)*f,bi*f); }
