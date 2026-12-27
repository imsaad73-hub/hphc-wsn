// dump one deployment: node positions, rank, label, parent, reporting dimension (seed as in sim)
#include "hphc.hpp"
#include <cstdio>
using namespace hphc;
int main(int c,char**v){ Params P;P.n=atoi(v[1]);P.L=atof(v[2]);P.mapping=c>4?atoi(v[4]):0; Net N(P,atoll(v[3])); Hphc H(N); H.epoch(); printf("node,x,y,rank,label,parent,dim\n"); for(int i=0;i<P.n;i++){int r=H.rk[i];printf("%d,%.2f,%.2f,%d,%d,%d,%d\n",i,N.x[i],N.y[i],r,r^(r>>1),H.par[i],H.lose[i]);} printf("%d,%.2f,%.2f,-1,-1,-1,-1\n",P.n,N.x[P.n],N.y[P.n]);}
