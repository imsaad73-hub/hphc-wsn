// usage: sim mode proto n L seed key=value...   modes: steady, life, fail
#include "hphc.hpp"
#include <cstdio>
#include <cstring>
#include <memory>
using namespace hphc;
int main(int c,char**v){ std::string mode=v[1],pr=v[2]; Params P; P.n=atoi(v[3]);P.L=atof(v[4]); uint64_t seed=atoll(v[5]); double f=0; int rounds=200; bool area=false; std::string tag="base";
  for(int i=6;i<c;i++){ std::string s=v[i]; auto e=s.find('='); std::string k=s.substr(0,e),val=s.substr(e+1); double x=atof(val.c_str());
    if(k=="f")f=x; else if(k=="rounds")rounds=x; else if(k=="lambda")P.lambda=x; else if(k=="map")P.mapping=x; else if(k=="fb")P.fallback=x; else if(k=="ea")P.energyAware=x; else if(k=="epoch")P.epoch=x; else if(k=="E0")P.E0=x; else if(k=="sigma")P.sigma=x; else if(k=="merge")P.merge=x; else if(k=="rec")P.recover=x; else if(k=="poserr")P.poserr=x; else if(k=="mega")P.mega=x; else if(k=="evals")P.evals=x; else if(k=="area")area=x; else if(k=="tag")tag=val; }
  Net N(P,seed); std::mt19937_64 fr(seed+777); std::unique_ptr<Proto> A(make(pr,N)); double deg=0; for(int i=0;i<P.n;i++)deg+=N.nb[i].size(); deg/=P.n;
  if(mode=="steady"){ long s=0,d=0; double lat=0;int nl=0; for(int t=0;t<rounds;t++){ vector<Hop> T; bool sm=t%10==5; if(sm)N.trace=&T; auto R=A->step(); N.trace=nullptr; if(sm){Slots Q(N);Q.run(T);lat+=Q.last;nl++;} s+=R.sources;d+=R.delivered; }
    double m=0,q=0; for(int i=0;i<P.n;i++)m+=P.E0-N.E[i]; m/=P.n; double mx=0; for(int i=0;i<P.n;i++){double e=P.E0-N.E[i];q+=(e-m)*(e-m);mx=std::max(mx,e);} 
    printf("steady,%s,%s,%d,%g,%llu,%.3f,%.6f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%d,%d\n",tag.c_str(),pr.c_str(),P.n,P.L,(unsigned long long)seed,deg,(double)d/s,N.spent/d*1e6,(double)N.dataFrames/d,lat/nl*P.slot*1e3,N.ctrl/N.spent,std::sqrt(q/P.n)/m,mx/m,A->maxFan,N.layoutsTried); }
  else if(mode=="embed"){ Hphc*H=dynamic_cast<Hphc*>(A.get()); H->epoch(); int d=H->d; auto D=[&](int a,int b){return std::hypot(N.x[a]-N.x[b],N.y[a]-N.y[b]);}; for(int b=0;b<d;b++){ double l=0,e=0;int k=0,dir=0; for(int i=0;i<P.n;i++){int w=H->nbr(i,b); if(w<0)continue; l+=D(i,w);e+=N.etx(i,w);k++;dir+=N.pd[i][w]>=P.minPrr;} printf("embed,%s,%d,%llu,dim%d,%.3f,%.4f,%.4f\n",tag.c_str(),P.n,(unsigned long long)seed,b,l/k,e/k,(double)dir/k); }
    double l=0,e=0;int dir=0; for(int i=0;i+1<P.n;i++){int a=H->at[i],w=H->at[i+1];l+=D(a,w);e+=N.etx(a,w);dir+=N.pd[a][w]>=P.minPrr;} printf("embed,%s,%d,%llu,path,%.3f,%.4f,%.4f\n",tag.c_str(),P.n,(unsigned long long)seed,l/(P.n-1),e/(P.n-1),(double)dir/(P.n-1)); }
  else if(mode=="life"){ // FND: first node death; T90: first epoch in which fewer than 90% of the n deployed nodes are heard per round
    long s=0,d=0,w=0; double fnd=0,t90=0; while(A->round<200000){ auto R=A->step(); s+=R.sources;d+=R.delivered;w+=R.delivered; if(!fnd&&N.aliveCount()<P.n)fnd=A->round; if(A->round%P.epoch==0){ if(w<0.9*P.n*P.epoch){t90=A->round-P.epoch;break;} w=0; } }
    printf("life,%s,%s,%d,%g,%llu,%.0f,%.0f,%.6f\n",tag.c_str(),pr.c_str(),P.n,P.L,(unsigned long long)seed,fnd,t90,(double)d/s); }
  else if(mode=="fail"){ int t0=45; vector<double> p; double et=0,dt=0; for(int t=0;t<t0+55;t++){ if(t==t0){ vector<int> id(P.n);std::iota(id.begin(),id.end(),0);std::shuffle(id.begin(),id.end(),fr); if(area){ std::uniform_real_distribution<double> V(0,P.L); double cx=V(fr),cy=V(fr); auto q=[&](int i){return std::hypot(N.x[i]-cx,N.y[i]-cy);}; std::sort(id.begin(),id.end(),[&](int a,int b){return q(a)<q(b);}); } // area: the nodes nearest to a random point
      for(int i=0;i<(int)std::lround(f*P.n);i++)N.alive[id[i]]=0; } double e0=N.spent; auto R=A->step(); p.push_back((double)R.delivered/std::max(1,R.sources)); if(t>=45&&t<60){et+=N.spent-e0;dt+=R.delivered;} }
    double a=0,b=0,z=0; for(int t=30;t<45;t++)a+=p[t]/15; for(int t=45;t<60;t++)b+=p[t]/15; for(int t=60;t<80;t++)z+=p[t]/20; double re=(double)N.reach(N.alive)/N.aliveCount();
    printf("fail,%s,%s,%d,%g,%llu,%g,%.5f,%.5f,%.5f,%.5f,%.5f,%.2f",tag.c_str(),pr.c_str(),P.n,P.L,(unsigned long long)seed,f,a,p[45],b,z,re,et/std::max(1.0,dt)*1e6); for(int t=40;t<70;t++)printf(",%.4f",p[t]); puts(""); }
}
