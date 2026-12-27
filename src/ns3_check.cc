// Packet-level run in ns-3.41: IEEE 802.15.4 unslotted CSMA/CA, ACKs, interference. Same link losses, plans and routes as sim.
// usage: ns3_check proto n L seed rounds window_s
#include "ns3/core-module.h"
#include "ns3/network-module.h"
#include "ns3/mobility-module.h"
#include "ns3/lr-wpan-module.h"
#include "ns3/spectrum-module.h"
#include "ns3/propagation-module.h"
#include "hphc.hpp"
#include <memory>
#include <map>
#include <set>
#include <deque>
using namespace ns3; using std::vector;
struct Block{int round,to;std::vector<int> src;};
struct Hdr:public Header{ uint32_t id=0; static TypeId GetTypeId(){static TypeId t=TypeId("HphcHdr").SetParent<Header>().AddConstructor<Hdr>();return t;} TypeId GetInstanceTypeId()const override{return GetTypeId();}
  void Print(std::ostream&)const override{} uint32_t GetSerializedSize()const override{return 8;} void Serialize(Buffer::Iterator i)const override{i.WriteU32(id);i.WriteU32(0);} uint32_t Deserialize(Buffer::Iterator i)override{id=i.ReadU32();i.ReadU32();return 8;} };
struct Tx{uint32_t id;int nh;int tries;};
hphc::Net* N; hphc::Proto* A; int n,S,rounds; vector<Ptr<LrWpanNetDevice>> dev; std::map<uint32_t,Block> blocks; uint32_t nid=1;
vector<std::deque<Tx>> q; vector<char> busy; vector<int> parent,expect,height; vector<vector<int>> hold; vector<char> sent; vector<std::set<uint32_t>> seen; int cur=-1; double W=1.0; vector<double> doneT; vector<std::set<int>> got; long frames=0;
Ptr<UniformRandomVariable> R;
void pump(int u){ if(busy[u]||q[u].empty())return; busy[u]=1; Tx&t=q[u].front(); Ptr<Packet> p=Create<Packet>(100); Hdr h;h.id=t.id;p->AddHeader(h); McpsDataRequestParams r; r.m_dstPanId=1; r.m_dstAddr=Mac16Address((uint16_t)(t.nh+1)); r.m_txOptions=TX_OPTION_ACK; dev[u]->GetMac()->McpsDataRequest(r,p); }
void fwd(int u,uint32_t id){ int w=N->nxt[u][blocks[id].to]; if(w<0)return; q[u].push_back({id,w,0}); pump(u); }
void conf(int u,McpsDataConfirmParams c){ busy[u]=0; if(q[u].empty())return; Tx t=q[u].front(); q[u].pop_front(); if(c.m_status!=LrWpanMacStatus::SUCCESS&&++t.tries<3)q[u].push_back(t); Simulator::Schedule(MicroSeconds(500+R->GetValue(0,2000)),&pump,u); }
void report(int u){ if(sent[u]||parent[u]<0)return; sent[u]=1; uint32_t id=nid++; blocks[id]={cur,parent[u],hold[u]}; hold[u].clear(); fwd(u,id); }
void timeout(int u,int r){ if(r==cur)report(u); }
void ind(int u,McpsDataIndicationParams,Ptr<Packet> p){ Hdr h;p->RemoveHeader(h); if(!seen[u].insert(h.id).second)return; Block&b=blocks[h.id]; if(b.to!=u){fwd(u,h.id);return;}
  if(u==S){ for(int s:b.src)got[b.round].insert(s); doneT[b.round]=Simulator::Now().GetSeconds()-10.0*b.round-1; return; }
  if(b.round!=cur)return; if(sent[u]){ uint32_t id=nid++; blocks[id]={cur,parent[u],b.src}; fwd(u,id); return; } hold[u].insert(hold[u].end(),b.src.begin(),b.src.end()); if(--expect[u]==0)report(u); }
void start(int r){ cur=r; std::vector<std::pair<int,int>> plan; N->plan=&plan; A->step(); N->plan=nullptr; parent.assign(n+1,-1);expect.assign(n+1,0);height.assign(n+1,0);sent.assign(n+1,0);hold.assign(n+1,{}); 
  for(auto&e:plan){ parent[e.first]=e.second; expect[e.second]++; height[e.second]=std::max(height[e.second],height[e.first]+1); } for(int i=0;i<n;i++)hold[i]={i};
  // the last wait must end inside the period: chains are as high as the network
  double w=std::min(0.25,(8.5-W)/std::max(1,height[S])); for(int i=0;i<n;i++){ if(!expect[i])Simulator::Schedule(Seconds(R->GetValue(0,W)),&report,i); else Simulator::Schedule(Seconds(W+w*height[i]),&timeout,i,r);} }
void txb(Ptr<const Packet> p){ if(p->GetSize()>60)frames++; }
int main(int c,char**v){ hphc::Params P; std::string pr=v[1]; P.n=n=atoi(v[2]);P.L=atof(v[3]); uint64_t seed=atoll(v[4]); rounds=atoi(v[5]); if(c>6)W=atof(v[6]); S=n; hphc::Net NN(P,seed); N=&NN; N->ideal=true; std::unique_ptr<hphc::Proto> AA(hphc::make(pr,NN)); A=AA.get(); RngSeedManager::SetSeed(1+seed%100000);
  R=CreateObject<UniformRandomVariable>(); NodeContainer nodes; nodes.Create(n+1); Ptr<SingleModelSpectrumChannel> ch=CreateObject<SingleModelSpectrumChannel>(); Ptr<MatrixPropagationLossModel> L=CreateObject<MatrixPropagationLossModel>(); L->SetDefaultLoss(300); ch->AddPropagationLossModel(L); ch->SetPropagationDelayModel(CreateObject<ConstantSpeedPropagationDelayModel>());
  LrWpanSpectrumValueHelper sv; Ptr<SpectrumValue> psd=sv.CreateNoisePowerSpectralDensity(11); (*psd)*=std::pow(10,0.6); vector<Ptr<MobilityModel>> mob;
  for(int i=0;i<=n;i++){ Ptr<ConstantPositionMobilityModel> m=CreateObject<ConstantPositionMobilityModel>(); m->SetPosition(Vector(NN.x[i],NN.y[i],0)); mob.push_back(m); Ptr<LrWpanNetDevice> d=CreateObject<LrWpanNetDevice>(); d->SetChannel(ch); d->GetPhy()->SetMobility(m); nodes.Get(i)->AddDevice(d); d->GetMac()->SetShortAddress(Mac16Address((uint16_t)(i+1))); d->GetMac()->SetPanId(1); d->GetPhy()->SetNoisePowerSpectralDensity(psd); d->GetPhy()->SetRxSensitivity(-106.58);
    d->GetMac()->SetMcpsDataConfirmCallback(MakeBoundCallback(&conf,i)); d->GetMac()->SetMcpsDataIndicationCallback(MakeBoundCallback(&ind,i)); d->GetPhy()->TraceConnectWithoutContext("PhyTxBegin",MakeCallback(&txb)); dev.push_back(d); }
  for(int i=0;i<=n;i++)for(int j=i+1;j<=n;j++)L->SetLoss(mob[i],mob[j],NN.loss[i][j]);
  q.resize(n+1);busy.assign(n+1,0);seen.resize(n+1);doneT.assign(rounds,0);got.resize(rounds); for(int r=0;r<rounds;r++)Simulator::Schedule(Seconds(1+10.0*r),&start,r); Simulator::Stop(Seconds(1+10.0*rounds)); Simulator::Run();
  double d=0,l=0; for(int r=0;r<rounds;r++){d+=got[r].size();l+=doneT[r];} printf("ns3,%s,%d,%g,%llu,%g,%.5f,%.4f,%.2f\n",pr.c_str(),n,P.L,(unsigned long long)seed,W,d/rounds/n,frames/std::max(1.0,d),1e3*l/rounds); Simulator::Destroy(); }
