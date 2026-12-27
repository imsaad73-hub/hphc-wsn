// HPHC and baseline data-gathering protocols: shared engine.
// Channel: log-distance path loss + static log-normal shadowing, IEEE 802.15.4 O-QPSK error model.
#pragma once
#include <vector>
#include <cmath>
#include <random>
#include <algorithm>
#include <queue>
#include <string>
#include <numeric>
#include <cstdint>
#include <functional>
namespace hphc {
using std::vector;
struct Params {
  int n=256; double L=1000, r=150;            // nodes, field side (m), nominal range (m)
  double ptx=0, pl0=40.05, gamma=3.0, sigma=4; // dBm, dB at 1 m, exponent, shadowing dB
  double noise=-105;                           // dBm in 2 MHz (thermal -111 + 6 dB noise figure)
  double Eelec=50e-9, Eamp=10e-12, E0=2.0;     // J/bit, J/bit/m^2, J
  int Bdata=125, Bctrl=45, Back=11;            // bytes on air (PHY header included)
  int tries=4, epoch=20; double period=10, duty=0.001, rate=250e3;
  double slot=0.005;                           // s: frame + turnaround + ACK
  double minPrr=0.3;
  double lambda=1.0;                           // HPHC position weight
  int mapping=0;                               // 0 Hilbert/Gray, 1 random
  bool fallback=true, energyAware=true, merge=false; // merge: en-route merging at relays that still have to report
  double poserr=0;                             // RMS position error (m) of the coordinates protocols see; the radio uses true ones
  double mega=0;                               // EEMCR-S: mega-cluster edge (m); 0 = 2r/sqrt(10), the published rule
  int evals=900;                               // MSSO-MST: objective evaluations per search (30 x 30 as published)
  bool recover=false;                          // baselines: send to the sink when the aggregation point is silent
};
inline double ber154(double snrdB){ // O-QPSK DSSS, as in IEEE 802.15.4 Annex / ns-3 LrWpanErrorModel
  static const double C[17]={1,16,120,560,1820,4368,8008,11440,12870,11440,8008,4368,1820,560,120,16,1};
  double s=std::pow(10,snrdB/10),b=0; for(int k=2;k<=16;k++) b+=((k&1)?-1:1)*C[k]*std::exp(20*s*(1.0/k-1));
  return std::min(0.5,std::max(0.0,b*8.0/15/16)); }
inline double prr(double snr,int bytes){ return std::pow(1-ber154(snr),8.0*bytes); }
inline uint32_t hilbert(uint32_t N,uint32_t x,uint32_t y){ uint32_t rx,ry,d=0;
  for(uint32_t s=N/2;s>0;s/=2){ rx=(x&s)>0; ry=(y&s)>0; d+=s*s*((3*rx)^ry);
    if(ry==0){ if(rx==1){x=N-1-x;y=N-1-y;} std::swap(x,y);} } return d; }

struct Hop{int u,v,tries;bool ok;};
struct Net {
  Params P; int n,S; vector<double> x,y,xe,ye; vector<vector<double>> loss,pd,pc; vector<vector<int>> nb,inf;
  vector<double> E; vector<char> alive; std::mt19937_64 rng; int layoutsTried=0;
  vector<vector<double>> dist; vector<vector<int>> nxt; // routes known at the last epoch
  vector<char> aliveAtEpoch; vector<vector<char>> sus;  // sus[u][v]: u found v silent in this epoch
  double Et(int B){return 8.0*B*(P.Eelec+P.Eamp*P.r*P.r);} double Er(int B){return 8.0*B*P.Eelec;}
  double spent=0,ctrl=0; long frames=0,dataFrames=0; bool isCtrl=false; vector<Hop>* trace=nullptr; bool ideal=false; vector<std::pair<int,int>>* plan=nullptr; // ideal+plan: list the logical transfers of a round
  std::uniform_real_distribution<double> U{0,1};
  Net(const Params&p,uint64_t seed):P(p),n(p.n),S(p.n),rng(seed){
    do{ make(); layoutsTried++; }while(!connected());
    E.assign(n+1,P.E0); alive.assign(n+1,1); refresh();
    xe=x;ye=y; if(P.poserr>0){ std::mt19937_64 er(seed*7919+13); std::normal_distribution<double> Z(0,P.poserr/std::sqrt(2.0)); for(int i=0;i<n;i++){double a=Z(er),b=Z(er); xe[i]=std::clamp(x[i]+a,0.0,P.L); ye[i]=std::clamp(y[i]+b,0.0,P.L);} } }
  void make(){ x.assign(n+1,0);y=x; for(int i=0;i<n;i++){x[i]=U(rng)*P.L;y[i]=U(rng)*P.L;} x[n]=P.L/2;y[n]=0;
    std::normal_distribution<double> N(0,P.sigma); loss.assign(n+1,vector<double>(n+1,0)); pd=loss;pc=loss; nb.assign(n+1,{});inf=nb;
    for(int i=0;i<=n;i++)for(int j=i+1;j<=n;j++){ double d=std::max(1.0,std::hypot(x[i]-x[j],y[i]-y[j]));
      double l=P.pl0+10*P.gamma*std::log10(d)+N(rng); loss[i][j]=loss[j][i]=l; double snr=P.ptx-l-P.noise;
      double a=prr(snr,P.Back); pd[i][j]=pd[j][i]=prr(snr,P.Bdata)*a; pc[i][j]=pc[j][i]=prr(snr,P.Bctrl);
      if(pd[i][j]>=P.minPrr){nb[i].push_back(j);nb[j].push_back(i);} if(snr>-8){inf[i].push_back(j);inf[j].push_back(i);} } }
  int reach(const vector<char>&al){ vector<char> v(n+1,0); vector<int> q{S}; v[S]=1; int c=0; while(!q.empty()){int u=q.back();q.pop_back(); for(int w:nb[u]) if(!v[w]&&al[w]){v[w]=1;c++;q.push_back(w);} } return c; }
  bool connected(){ vector<char> a(n+1,1); return reach(a)==n; }
  int aliveCount(){int c=0;for(int i=0;i<n;i++)c+=alive[i];return c;}
  void refresh(){ // all-pairs min-ETX routes over live nodes; identical service for every protocol
    sus.assign(n+1,vector<char>(n+1,0)); if(aliveAtEpoch==alive)return; // same live set, same routes
    aliveAtEpoch=alive; dist.assign(n+1,vector<double>(n+1,1e18)); nxt.assign(n+1,vector<int>(n+1,-1));
    typedef std::pair<double,int> pr;
    for(int t=0;t<=n;t++){ if(!alive[t])continue; auto&D=dist[t]; D[t]=0; std::priority_queue<pr,vector<pr>,std::greater<pr>> q; q.push({0,t});
      while(!q.empty()){auto [c,u]=q.top();q.pop(); if(c>D[u])continue; for(int w:nb[u]) if(alive[w]&&(u!=S||t==S)){ double e=c+1/pd[u][w]; if(e<D[w]-1e-12){D[w]=e;nxt[w][t]=u;q.push({e,w});} } } } }
  double etx(int u,int v){return dist[v][u];}
  void use(int u,double e){ if(u==S||ideal)return; e=std::min(e,std::max(0.0,E[u])); E[u]-=e; spent+=e; if(isCtrl)ctrl+=e; }
  // one acknowledged link-layer exchange
  bool link(int u,int v,int B){ if(ideal)return true; int k=0;bool ok=false; double p=B==P.Bdata?pd[u][v]:pc[u][v];
    while(k<P.tries&&!ok){k++; use(u,Et(B)); frames++; if(!isCtrl)dataFrames++; if(alive[v]){ use(v,Er(B)); if(U(rng)<p){ok=true;use(v,Et(P.Back));use(u,Er(P.Back));} } }
    if(trace) trace->push_back({u,v,k,ok}); if(!ok&&!alive[v]) sus[u][v]=1; return ok; }
  // end-to-end transfer over the common substrate, with hop-level detour round silent neighbours
  bool send(int u,int v,int B){ return sendTo(u,v,B,[](int){return false;})==v; }
  template<class F> int sendTo(int u,int v,int B,F absorb){ if(u==v)return v; int c=u,ttl=4*(int)std::sqrt(n)+8; vector<char> seen(n+1,0); 
    while(c!=v&&ttl-->0){ seen[c]=1; int w=nxt[c][v]; bool ok=false; int att=0; vector<char> bad(0);
      vector<int> tried;
      while(att<3){ if(w<0||sus[c][w]||seen[w]||std::find(tried.begin(),tried.end(),w)!=tried.end()){ double b=1e17;w=-1; for(int z:nb[c]) if(!sus[c][z]&&!seen[z]&&(z!=S||v==S)&&std::find(tried.begin(),tried.end(),z)==tried.end()){double e=1/pd[c][z]+dist[v][z]; if(e<b){b=e;w=z;}} if(w<0)return -1; }
        att++; if(link(c,w,B)){ok=true;break;} tried.push_back(w); if(w==v&&!alive[v])return -1; }
      if(!ok)return -1; c=w; if(c!=v&&absorb(c))return c; }
    return c==v?v:-1; }
  void bcast(int u,int B){ use(u,Et(B)); frames++; for(int w:nb[u]) if(w!=S&&alive[w]) use(w,Er(B)); }
};
// conflict-free slot assignment for the frames of one round (two-hop interference), returns slots until the last BS arrival
struct Slots{ Net&N; vector<vector<char>> tb,rb; vector<int> ready; int last=0;
  Slots(Net&N):N(N),tb(N.n+1),rb(N.n+1),ready(N.n+1,0){}
  static bool g(vector<char>&v,int s){return s<(int)v.size()&&v[s];} static void m(vector<char>&v,int s){if(s>=(int)v.size())v.resize(s+64,0);v[s]=1;}
  void run(vector<Hop>&T){ for(auto&h:T){ int s=ready[h.u]; for(int k=0;k<h.tries;k++){ while(g(tb[h.u],s)||g(rb[h.v],s))s++;
        m(tb[h.u],s);m(rb[h.u],s);m(tb[h.v],s);m(rb[h.v],s); for(int w:N.inf[h.u])m(rb[w],s); for(int w:N.inf[h.v])m(tb[w],s); s++; }
      ready[h.u]=std::max(ready[h.u],s); if(h.ok)ready[h.v]=std::max(ready[h.v],s); if(h.ok&&h.v==N.S)last=std::max(last,s);} } };

struct Round{int sources=0,delivered=0;};
struct Proto{ Net&N; int n,S; vector<vector<int>> held; int round=0; int maxFan=0; Proto(Net&N):N(N),n(N.n),S(N.S){} virtual ~Proto(){}
  virtual void epoch()=0; virtual void gather()=0;
  bool move(int u,int v){ if(!N.send(u,v,N.P.Bdata)) return false; if(N.plan)N.plan->push_back({u,v}); auto&a=held[u];auto&b=held[v]; b.insert(b.end(),a.begin(),a.end()); a.clear(); return true; }
  Round step(){ if(round%N.P.epoch==0){ N.refresh(); N.isCtrl=true; for(int i=0;i<n;i++)if(N.alive[i])N.bcast(i,N.P.Bctrl); epoch(); N.isCtrl=false; }
    held.assign(n+1,{}); Round R; for(int i=0;i<n;i++)if(N.alive[i]){held[i]={i};R.sources++;}
    gather(); R.delivered=held[S].size(); for(int i=0;i<n;i++)if(N.alive[i])N.use(i,N.P.duty*N.P.period*N.P.rate*N.P.Eelec);
    for(int i=0;i<n;i++)if(N.alive[i]&&N.E[i]<=0)N.alive[i]=0; round++; return R; } };

struct Hphc:Proto{ int d=0; vector<int> at,rk; vector<int> par,lose; int root=-1; vector<int> alt; // at[rank]=node or -1
  Hphc(Net&N):Proto(N){ while((1<<d)<n)d++; vector<std::pair<uint32_t,int>> h; for(int i=0;i<n;i++){uint32_t k=hilbert(1024,std::min(1023.,N.xe[i]/N.P.L*1024),std::min(1023.,N.ye[i]/N.P.L*1024)); h.push_back({N.P.mapping==1?(uint32_t)N.rng():k,i});}
    std::sort(h.begin(),h.end()); at.assign(1<<d,-1);rk.assign(n,0); for(int i=0;i<n;i++){at[i]=h[i].second;rk[h[i].second]=i;} }
  // vertex label g(i)=i^(i>>1); flipping label bit b maps rank i to its mirror inside the 2^(b+1) block
  int nbr(int u,int b){ int i=rk[u],g=i^(i>>1); g^=1<<b; int r=0; for(int k=g;k;k>>=1) r^=k; return at[r]; }
  double score(int u){ double s=-N.P.lambda*N.etx(u,S)/scale; if(N.P.energyAware)s+=N.E[u]/N.P.E0; return s; } double scale=1;
  void epoch()override{ par.assign(n,-1);lose.assign(n,d);alt.assign(n,-2); vector<int> lead(1<<d,-1); for(int i=0;i<(1<<d);i++)if(at[i]>=0&&N.alive[at[i]]&&N.etx(at[i],S)<1e17)lead[i]=at[i];
    scale=1; for(int i=0;i<n;i++)if(N.alive[i]&&N.etx(i,S)<1e17)scale=std::max(scale,N.etx(i,S));
    for(int b=0;b<d;b++){ int m=1<<(d-b-1); for(int k=0;k<m;k++){int a=lead[2*k],c=lead[2*k+1]; int w=a<0?c:a; if(a>=0&&c>=0){ 
          // offer: a -> its dimension-b neighbour -> up the parent chain to c; reply c -> a
          int v=nbr(a,b); if(v<0||!N.alive[v]||N.etx(v,S)>1e17)v=c; N.send(a,v,N.P.Bctrl); while(v!=c&&par[v]>=0){N.send(v,par[v],N.P.Bctrl);v=par[v];} N.send(c,a,N.P.Bctrl);
          double sa=score(a),sc=score(c); w=sa>=sc?a:c; int l=w==a?c:a; par[l]=w;lose[l]=b; } lead[k]=w; } }
    root=lead[0]; vector<int> f(n,0); for(int i=0;i<n;i++)if(par[i]>=0)maxFan=std::max(maxFan,++f[par[i]]); }
  // Any holder of an undelivered block applies the same rule: parent, then dimensions above b, then the sink.
  int mv(int u,int v,int b){ int w=N.sendTo(u,v,N.P.Bdata,[&](int z){return N.P.merge&&z<n&&z!=u&&lose[z]>b;}); if(w<0)return -1; if(N.plan)N.plan->push_back({u,w}); auto&a=held[u];auto&t=held[w]; t.insert(t.end(),a.begin(),a.end()); a.clear(); return w; }
  bool carry(int w,int b,int depth){ if(w==S)return true; while(w!=root&&lose[w]<=b){ if(alt[w]==-2){int h=mv(w,par[w],b); if(h>=0){w=h;continue;}} if(alt[w]==-2&&!N.alive[par[w]])alt[w]=-1; return fall(w,b,depth+1);} return true; }
  bool fall(int u,int b,int depth=0){ if(!N.P.fallback)return false; int h; if(depth>d)return mv(u,S,b)>=0; if(alt[u]==S)return mv(u,S,b)>=0;
    if(alt[u]>=0&&(h=mv(u,alt[u],b))>=0)return carry(h,b,depth);
    vector<std::pair<double,int>> c; double ds=N.etx(u,S); for(int k=b+1;k<d;k++){int v=nbr(u,k); if(v>=0&&v!=par[u]&&N.aliveAtEpoch[v]&&N.etx(u,v)<ds)c.push_back({N.etx(u,v),v});} std::sort(c.begin(),c.end());
    for(auto&q:c) if((h=mv(u,q.second,b))>=0){alt[u]=q.second;return carry(h,b,depth);} alt[u]=S; return mv(u,S,b)>=0; }
  void gather()override{ vector<vector<int>> lv(d); for(int i=0;i<n;i++)if(N.alive[i]&&par[i]>=0)lv[lose[i]].push_back(i);
    for(int b=0;b<d;b++)for(int u:lv[b]){ if(alt[u]!=-2){fall(u,b);continue;} if(mv(u,par[u],b)<0){ if(!N.alive[par[u]]&&N.P.fallback)alt[u]=-1; fall(u,b);} }
    if(root>=0&&N.alive[root])if(!move(root,S))move(root,S); } };

struct Cluster:Proto{ vector<int> ch; vector<char> off; vector<int> last; bool heed; int ep=0; Cluster(Net&N,bool h):Proto(N),last(N.n,-1000),heed(h){}
  void epoch()override{ ch.assign(n,-1); off.assign(n,0); vector<int> H; const double p=0.05; int cyc=(int)std::lround(1/p); vector<int> al; for(int i=0;i<n;i++)if(N.alive[i])al.push_back(i); if(al.empty())return;
    if(!heed){ if(ep%cyc==0)std::fill(last.begin(),last.end(),-1000); double T=p/(1-p*(ep%cyc)); for(int i:al)if(last[i]<0&&N.U(N.rng)<T){H.push_back(i);last[i]=ep;} if(H.empty())H.push_back(al[N.rng()%al.size()]);
      for(int i:al)N.bcast(i,N.P.Bctrl); }
    else { vector<double> pr(n);vector<char> tent(n,0),fin(n,0); double em=0; for(int i:al){em=std::max(em,N.E[i]);}
      for(int i:al)pr[i]=std::max(p*N.E[i]/N.P.E0,1e-4); vector<double> cost(n); for(int i:al){int k=0;for(int w:N.nb[i])if(w!=S&&N.alive[w])k++;cost[i]=1.0/(k+1)+1e-6*i;}
      vector<char> done(n,0); bool any=true; while(any){ any=false; vector<int> nt; for(int i:al){ if(done[i])continue; any=true; int best=tent[i]?i:-1; for(int w:N.nb[i])if(w!=S&&N.alive[w]&&tent[w]&&(best<0||cost[w]<cost[best]))best=w;
            if(best>=0){ if(best==i){ if(pr[i]>=1){fin[i]=1;} else {} } } else if(pr[i]>=1||N.U(N.rng)<=pr[i])nt.push_back(i); }
          for(int i:nt){tent[i]=1;N.bcast(i,N.P.Bctrl);} for(int i:al)if(!done[i]){if(pr[i]>=1)done[i]=1;pr[i]=std::min(1.0,2*pr[i]);} }
      for(int i:al){int best=tent[i]?i:-1;for(int w:N.nb[i])if(w!=S&&N.alive[w]&&tent[w]&&(best<0||cost[w]<cost[best]))best=w; fin[i]=best==i||best<0;} for(int i:al)if(fin[i]){H.push_back(i);N.bcast(i,N.P.Bctrl);} }
    vector<char> isH(n,0);for(int h:H)isH[h]=1; for(int i:al){ if(isH[i]){ch[i]=i;continue;} double b=1e17;for(int h:H)if(N.etx(i,h)<b){b=N.etx(i,h);ch[i]=h;} if(ch[i]>=0)N.send(i,ch[i],N.P.Bctrl);} for(int h:H)N.bcast(h,N.P.Bctrl); ep++; }
  void gather()override{ for(int i=0;i<n;i++)if(N.alive[i]&&ch[i]>=0&&ch[i]!=i){ if(!N.P.recover){ if(!N.sus[i][ch[i]])move(i,ch[i]); } else if(N.sus[i][ch[i]]||off[i]||!move(i,ch[i])){ off[i]=1; move(i,S);} } for(int i=0;i<n;i++)if(N.alive[i]&&ch[i]==i)move(i,S); } };

struct Chain:Proto{ vector<int> c; bool bin; vector<char> gone; Chain(Net&N,bool b):Proto(N),bin(b){}
  void epoch()override{ bool same=!c.empty(); for(int u:c)if(!N.alive[u])same=false; if(same)return; c.clear(); gone.assign(n,0); vector<char> in(n,0); int cur=-1;double b=-1; for(int i=0;i<n;i++)if(N.alive[i]&&N.etx(i,S)<1e17){double q=std::hypot(N.xe[i]-N.xe[S],N.ye[i]-N.ye[S]);if(q>b){b=q;cur=i;}}
    while(cur>=0){c.push_back(cur);in[cur]=1;int nx=-1;double m=1e18;for(int i=0;i<n;i++)if(!in[i]&&N.alive[i]&&N.etx(i,S)<1e17){double q=std::hypot(N.xe[i]-N.xe[cur],N.ye[i]-N.ye[cur]);if(q<m){m=q;nx=i;}}cur=nx;} }
  void xfer(int u,int v){ if(!N.alive[u])return; if(!move(u,v)){ if(!N.alive[v])gone[v]=1; if(N.P.recover)move(u,S);} }
  void gather()override{ vector<int> a; for(int u:c)if(!gone[u])a.push_back(u); int m=a.size(); if(!m)return; int L=round%m;
    if(!bin){ for(int i=0;i<L;i++)xfer(a[i],a[i+1]); for(int i=m-1;i>L;i--)xfer(a[i],a[i-1]); }
    else { vector<int> q=a; int l=L; while(q.size()>1){ vector<int> z; for(size_t i=0;i<q.size();i+=2){ if(i+1==q.size()){z.push_back(q[i]);continue;} int w=((int)(i+1)==l)?1:((int)i==l?0:(L>>1)&1); xfer(q[i+1-w],q[i+w]); z.push_back(q[i+w]); } l/=2; q=z; } }
    if(N.alive[a[L]])move(a[L],S);  /* a dead leader's silence is noticed by the sink */ else gone[a[L]]=1; } };

struct Tree:Proto{ vector<int> ord; Tree(Net&N):Proto(N){} 
  void epoch()override{ ord.clear(); for(int i=0;i<n;i++)if(N.alive[i]&&N.etx(i,S)<1e17)ord.push_back(i); std::sort(ord.begin(),ord.end(),[&](int a,int b){return N.etx(a,S)>N.etx(b,S);}); for(int i:ord)N.bcast(i,N.P.Bctrl); }
  void gather()override{ for(int u:ord)if(N.alive[u]){ vector<int> tried; for(int k=0;k<3;k++){ double b=1e17;int w=-1; for(int z:N.nb[u])if(!N.sus[u][z]&&N.etx(z,S)<N.etx(u,S)&&std::find(tried.begin(),tried.end(),z)==tried.end()){double e=1/N.pd[u][z]+N.etx(z,S);if(e<b){b=e;w=z;}} if(w<0)break;
        if(N.link(u,w,N.P.Bdata)){ if(N.plan)N.plan->push_back({u,w});auto&a=held[u];held[w].insert(held[w].end(),a.begin(),a.end());a.clear();break;} tried.push_back(w);} if(N.P.recover&&!held[u].empty())move(u,S); } } };
// Recent baselines. Both build a schedule of (sender, receiver) transfers; a receiver merges what it holds.
struct Sched:Proto{ vector<std::pair<int,int>> sc; vector<char> off; Sched(Net&N):Proto(N){}
  double D(int a,int b){return std::hypot(N.xe[a]-N.xe[b],N.ye[a]-N.ye[b]);}
  void play(){ for(auto&t:sc){ int u=t.first,v=t.second; if(!N.alive[u]||held[u].empty())continue; if(v==S){move(u,S);continue;}
      if(!N.P.recover){ if(!N.sus[u][v])move(u,v); } else if(N.sus[u][v]||off[u]||!move(u,v)){ off[u]=1; move(u,S);} } } };
// MSSO-MST (Yang et al., Sci Rep 2024): K=0.05N heads minimising F=0.5 f1+0.5 f2, one relay per head minimising 0.5 g1+0.5 g2,
// relays forward to the relay nearer the sink with the least E_TX(d)/(E_i E_j). The objective is minimised by swap search with the published budget.
struct Msso:Sched{ using Sched::Sched; int K=0;
  double etxd(double q){ return q<87.7?50e-9+10e-12*q*q:50e-9+0.0013e-12*q*q*q*q; }
  void epoch()override{ sc.clear(); off.assign(n,0); vector<int> al; for(int i=0;i<n;i++)if(N.alive[i]&&N.etx(i,S)<1e17)al.push_back(i); int m=al.size(); if(!m)return; K=std::max(1,(int)std::lround(0.05*m));
    double sB=0,sE=0; for(int i:al){sB+=D(i,S);sE+=N.E[i];}
    auto FC=[&](const vector<int>&H){ double cb=0,ce=0,intra=0,inter=0; for(int h:H){cb+=D(h,S);ce+=N.E[h];} for(int i:al){double b=1e18;for(int h:H)b=std::min(b,D(i,h));intra+=b;}
      for(int a=0;a<K;a++)for(int b=a+1;b<K;b++)inter+=D(H[a],H[b]); int o=std::max(1,m-K); intra/=o; inter=K>1?inter/(K*(K-1)/2.0):0; double f1=(intra+cb/K)/(inter+(sB-cb)/o+1e-9), f2=((sE-ce)/o)/(ce/K+1e-12); return .5*f1+.5*f2; };
    vector<int> p=al; std::shuffle(p.begin(),p.end(),N.rng); vector<int> H(p.begin(),p.begin()+K); vector<char> in(n,0); for(int h:H)in[h]=1; double f=FC(H);
    for(int t=1;t<N.P.evals&&m>K;t++){ int k=N.rng()%K,c=al[N.rng()%m]; if(in[c])continue; int o=H[k]; H[k]=c; double g=FC(H); if(g<f){f=g;in[o]=0;in[c]=1;} else H[k]=o; }
    vector<int> cl(n,-1); vector<vector<int>> M(K); for(int k=0;k<K;k++)cl[H[k]]=k; for(int i:al)if(cl[i]<0){double b=1e17;int w=-1;for(int k=0;k<K;k++)if(N.etx(i,H[k])<b){b=N.etx(i,H[k]);w=k;} cl[i]=w; if(w>=0)M[w].push_back(i);}
    vector<int> R(K); for(int k=0;k<K;k++)R[k]=M[k].empty()?H[k]:M[k][N.rng()%M[k].size()];
    double tE=0,tC=0;int tn=0; for(int k=0;k<K;k++)for(int i:M[k]){tE+=N.E[i];tC+=D(i,H[k]);tn++;}
    auto FR=[&](){ double a=0,b=0,c=0,e=0,ec=0,dc=0; int cn=0; for(int k=0;k<K;k++){a+=D(R[k],H[k]);b+=D(R[k],S);e+=N.E[R[k]]; if(R[k]!=H[k]){ec+=N.E[R[k]];dc+=D(R[k],H[k]);cn++;} for(int j=k+1;j<K;j++)c+=D(R[k],R[j]);}
      int o=std::max(1,tn-cn); if(K>1)c/=K*(K-1)/2.0; double g1=(a/K+b/K+c)/((tC-dc)/o+1e-9),g2=((tE-ec)/o)/(e/K+1e-12); return .5*g1+.5*g2; };
    f=FR(); for(int t=1;t<N.P.evals;t++){ int k=N.rng()%K; if(M[k].size()<2)continue; int o=R[k]; R[k]=M[k][N.rng()%M[k].size()]; double g=FR(); if(g<f)f=g; else R[k]=o; }
    for(int k=0;k<K;k++){ N.bcast(H[k],N.P.Bctrl); if(R[k]!=H[k])N.bcast(R[k],N.P.Bctrl); for(int i:M[k])N.send(i,H[k],N.P.Bctrl); }
    for(int k=0;k<K;k++)for(int i:M[k])if(i!=R[k])sc.push_back({i,H[k]}); for(int k=0;k<K;k++)if(R[k]!=H[k])sc.push_back({H[k],R[k]});
    vector<int> o(K); std::iota(o.begin(),o.end(),0); std::sort(o.begin(),o.end(),[&](int a,int b){return D(R[a],S)>D(R[b],S);});
    for(int k:o){ int nx=S; if(D(R[k],S)>87.7){ double b=1e300; for(int j=0;j<K;j++)if(D(R[j],S)<D(R[k],S)){ double w=etxd(D(R[k],R[j]))/(N.E[R[k]]*N.E[R[j]]+1e-12); if(w<b){b=w;nx=R[j];} } } sc.push_back({R[k],nx}); } }
  void gather()override{ play(); } };
// EEMCR-S (Prince et al., Sci Rep 2025, static-sink variant): square mega-clusters of four clusters; the node with most energy heads a cluster,
// the mega-head role rotates among the four heads every round, and mega-heads forward cell by cell towards the sink (the paper uses mobile collectors here).
struct Eemcr:Sched{ using Sched::Sched; int G=1; double w=0; vector<int> ch; vector<int> cell;
  void epoch()override{ off.assign(n,0); w=N.P.mega>0?N.P.mega:2*N.P.r/std::sqrt(10.0); G=std::max(1,(int)std::ceil(N.P.L/w-1e-9)); w=N.P.L/G; ch.assign(4*G*G,-1); cell.assign(n,-1);
    for(int i=0;i<n;i++)if(N.alive[i]&&N.etx(i,S)<1e17){ int a=std::min(2*G-1,(int)(N.xe[i]/(w/2))),b=std::min(2*G-1,(int)(N.ye[i]/(w/2))); int c=4*((b/2)*G+a/2)+((b&1)*2+((a^b)&1)); cell[i]=c; if(ch[c]<0||N.E[i]>N.E[ch[c]])ch[c]=i; }
    for(int c:ch)if(c>=0)N.bcast(c,N.P.Bctrl); for(int i=0;i<n;i++)if(cell[i]>=0&&ch[cell[i]]!=i)N.send(i,ch[cell[i]],N.P.Bctrl); }
  void gather()override{ sc.clear(); for(int i=0;i<n;i++)if(cell[i]>=0&&ch[cell[i]]!=i)sc.push_back({i,ch[cell[i]]}); vector<int> mh(G*G,-1),o; auto q=[&](int m){return std::hypot((m%G+.5)*w-N.xe[S],(m/G+.5)*w-N.ye[S]);};
    for(int m=0;m<G*G;m++){ for(int k=0;k<4&&mh[m]<0;k++)mh[m]=ch[4*m+(round+k)%4]; if(mh[m]<0)continue; o.push_back(m); for(int k=0;k<4;k++){int c=ch[4*m+k]; if(c>=0&&c!=mh[m])sc.push_back({c,mh[m]});} }
    std::sort(o.begin(),o.end(),[&](int a,int b){double x=q(a),y=q(b);return x!=y?x>y:a>b;}); vector<char> done(G*G,0);
    for(int m:o){ done[m]=1; int nx=S; double b=N.etx(mh[m],S); for(int k:o)if(!done[k]&&N.etx(mh[m],mh[k])<b&&N.etx(mh[k],S)<N.etx(mh[m],S)){b=N.etx(mh[m],mh[k]);nx=mh[k];} sc.push_back({mh[m],nx}); } play(); } };
// Chuang et al. (JISE 2007): the base station builds the hypercube bottom-up from positions. At level i every pair of i-cubes gets the
// connection (one of 2^i label shifts) with the least sum of squared link lengths; the longest connections are deleted until a cube has one
// left, and that pair is joined. A cube left over is doubled (each node its own dimension-0 neighbour). The head rotates every round.
struct Chuang:Sched{ using Sched::Sched; int d=0; vector<int> at; vector<int> hl; vector<char> built;
  double D2(int a,int b){double q=D(a,b);return q*q;}
  static vector<int> join(const vector<int>&A,const vector<int>&B,int t){ vector<int> R(A); int m=B.size(); for(int x=0;x<m;x++)R.push_back(B[x^t]); return R; }
  template<class Q> static vector<int> cube(vector<vector<int>> C,int&d,Q D2){ d=0; struct Ed{double w;int a,b,t;};
    while(C.size()>1){ int c=C.size(),m=C[0].size(); auto best=[&](int a,int b){ Ed e{1e300,a,b,0}; for(int t=0;t<m;t++){ double w=0; for(int x=0;x<m&&w<e.w;x++)w+=D2(C[a][x],C[b][x^t]); if(w<e.w){e.w=w;e.t=t;} } return e; };
      vector<Ed> E; for(int a=0;a<c;a++)for(int b=a+1;b<c;b++)E.push_back(best(a,b)); std::stable_sort(E.begin(),E.end(),[](const Ed&x,const Ed&y){return x.w>y.w;});
      vector<char> live(c,1),gone(E.size(),0); vector<vector<int>> adj(c); vector<int> deg(c,0); for(int k=0;k<(int)E.size();k++){adj[E[k].a].push_back(k);adj[E[k].b].push_back(k);deg[E[k].a]++;deg[E[k].b]++;}
      vector<vector<int>> X; int left=c; size_t ptr=0; auto del=[&](int k){ if(!gone[k]){gone[k]=1;deg[E[k].a]--;deg[E[k].b]--;} };
      while(left>0){ if(left==1){ for(int a=0;a<c;a++)if(live[a]){ vector<int> R; for(int v:C[a]){R.push_back(v);R.push_back(v);} X.push_back(R); live[a]=0; } left=0; break; }
        for(int a=0;a<c;a++)if(live[a]&&deg[a]==0){ for(int b=0;b<c;b++)if(b!=a&&live[b]){ E.push_back(best(a,b)); int k=E.size()-1; gone.push_back(0); adj[a].push_back(k);adj[b].push_back(k);deg[a]++;deg[b]++; } }
        for(;;){ int pick=-1; for(int a=0;a<c;a++)if(live[a]&&deg[a]==1) for(int k:adj[a])if(!gone[k]&&(pick<0||E[k].w<E[pick].w))pick=k; if(pick<0)break;
          int a=E[pick].a,b=E[pick].b; X.push_back(join(C[a],C[b],E[pick].t)); live[a]=live[b]=0; left-=2; for(int k:adj[a])del(k); for(int k:adj[b])del(k); }
        if(left>1){ int mx=-1; while(ptr<E.size()&&gone[ptr])ptr++; bool any=false; for(int a=0;a<c;a++)if(live[a]&&deg[a]==0)any=true; if(!any){ // longest remaining connection, recomputed ones included
            for(size_t k=ptr;k<E.size();k++)if(!gone[k]&&(mx<0||E[k].w>E[mx].w)){mx=k; if((int)k<c*(c-1)/2){ k=std::max(k,(size_t)(c*(c-1)/2)-1);} } if(mx>=0)del(mx); } } }
      C.swap(X); d++; }
    return C.empty()?vector<int>():C[0]; }
  void build(){ vector<vector<int>> C; for(int i=0;i<n;i++)if(N.alive[i]&&N.etx(i,S)<1e17)C.push_back({i}); at=cube(C,d,[&](int a,int b){return D2(a,b);}); built=N.alive; }
  void epoch()override{ off.assign(n,0); if(built!=N.alive)build(); hl.clear(); vector<char> in(n,0); for(int l=0;l<(int)at.size();l++)if(!in[at[l]]){in[at[l]]=1;hl.push_back(l);} for(int i=0;i<n;i++)if(N.alive[i])N.bcast(i,N.P.Bctrl); }
  int headLabel(){ int m=hl.size(); return m?hl[round%m]:-1; }
  void plan(int h){ sc.clear(); for(int k=0;k<d;k++)for(int u=0;u<(int)at.size();u++){ int x=u^h; if(x&&__builtin_ctz(x)==k&&at[u]!=at[u^(1<<k)])sc.push_back({at[u],at[u^(1<<k)]}); } sc.push_back({at[h],S}); }
  // a dead node's label passes, from the next round on, to the live node with the least sum of d^2/2^k to the label's neighbours
  void repair(){ for(int l=0;l<(int)at.size();l++)if(!N.alive[at[l]]){ int b=-1;double w=1e300; for(int i=0;i<n;i++)if(N.alive[i]&&N.etx(i,S)<1e17){ double q=0; for(int k=0;k<d;k++){int v=at[l^(1<<k)]; if(N.alive[v]&&v!=i)q+=D2(v,i)/(1<<k);} if(q<w){w=q;b=i;} } if(b>=0)at[l]=b; }
    hl.clear(); vector<char> in(n,0); for(int l=0;l<(int)at.size();l++)if(!in[at[l]]){in[at[l]]=1;hl.push_back(l);} }
  void gather()override{ int h=headLabel(); if(h<0)return; plan(h); play(); bool bad=false; for(int v:at)if(!N.alive[v])bad=true; if(bad)repair(); } };
inline Proto* make(const std::string&s,Net&N){ if(s=="HPHC")return new Hphc(N); if(s=="LEACH")return new Cluster(N,false); if(s=="HEED")return new Cluster(N,true); if(s=="PEGASIS")return new Chain(N,false); if(s=="CBB")return new Chain(N,true); if(s=="MSSO")return new Msso(N); if(s=="EEMCR")return new Eemcr(N); if(s=="CHUANG")return new Chuang(N); return new Tree(N); }
}
