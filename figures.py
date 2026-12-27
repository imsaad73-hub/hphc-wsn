# Draws Figures 1-9 of the article from the result files (180 mm wide, 8 pt text, 2 pt lines; PNG and 600 dpi RGB TIFF in figs/).
import os, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, numpy as np, pandas as pd
from scipy import stats
from PIL import Image
HERE=os.path.dirname(os.path.abspath(__file__)); R=os.path.join(HERE,'results',''); FIG=os.path.join(HERE,'figs'); os.makedirs(FIG,exist_ok=True)
plt.rcParams.update({'font.size':9,'axes.labelsize':9,'axes.titlesize':9,'axes.titlelocation':'left','legend.fontsize':8.5,'xtick.labelsize':8.5,'ytick.labelsize':8.5,'legend.frameon':False,'axes.spines.top':False,'axes.spines.right':False})
def panel_letter(ax,l,dx=-.18,dy=1.02): ax.text(dx,dy,l.upper(),transform=ax.transAxes,fontsize=10,fontweight='bold',ha='left',va='bottom')
from matplotlib import font_manager as fm
fn=[f for f in('Arial','Helvetica','Liberation Sans') if any(f==x.name for x in fm.fontManager.ttflist)]; print(fn); plt.rcParams['font.family']=fn[0] if fn else 'DejaVu Sans'; plt.rcParams['mathtext.fontset']='custom'
if fn:
    for k in('rm','it','bf'): plt.rcParams['mathtext.'+k]=fn[0]+{'rm':'','it':':italic','bf':':bold'}[k]
plt.rcParams['savefig.bbox']='standard'
def thick(fig):
    from matplotlib.lines import Line2D as L; from matplotlib.collections import LineCollection as LC, PathCollection as PC_; from matplotlib.patches import Patch
    from matplotlib.text import Annotation
    for a in fig.axes:
        for sp in a.spines.values(): sp.set_linewidth(2)
        a.tick_params(which='major',width=2,length=4)
    for o in fig.findobj():
        if isinstance(o,L) and o.get_linestyle() not in('None','',' ') and 0<o.get_linewidth()<2: o.set_linewidth(2)
        if isinstance(o,L): o.set_markeredgewidth(2) if o.get_marker() in('_','|') or str(o.get_marker()) in('2','3') else None
        if isinstance(o,LC): o.set_linewidth(2)
        if isinstance(o,PC_): o.set_linewidth(2)
        if isinstance(o,Patch) and o.get_edgecolor()[3]>0 and 0<o.get_linewidth()<2 and o is not fig.patch: o.set_linewidth(2)
        if isinstance(o,Annotation) and o.arrow_patch is not None: o.arrow_patch.set_linewidth(2)
def save(fig,name):
    thick(fig); fig.savefig(os.path.join(FIG,name+'.png'),dpi=300); fig.savefig(os.path.join(FIG,name+'_.png'),dpi=600); im=Image.open(os.path.join(FIG,name+'_.png')).convert('RGB'); im.save(os.path.join(FIG,name+'.tif'),compression='tiff_lzw',dpi=(600,600)); os.remove(os.path.join(FIG,name+'_.png')); plt.close(fig)
ORD=['HPHC','LEACH','HEED','PEGASIS','CBB','CTPA','MSSO','EEMCR','CHUANG']; NM={'CTPA':'CTP-A','MSSO':'MSSO-MST','EEMCR':'EEMCR-S','CHUANG':'Chuang-HC'}
C=dict(HPHC='#0B5CAD',LEACH='#B8432B',HEED='#8F5F00',PEGASIS='#7450A3',CBB='#3A7547',CTPA='#333333',MSSO='#A8478A',EEMCR='#007378',CHUANG='#6E4023'); M=dict(HPHC='o',LEACH='s',HEED='^',PEGASIS='D',CBB='v',CTPA='X',MSSO='P',EEMCR='<',CHUANG='h'); LS=dict(HPHC='-',LEACH='--',HEED='-.',PEGASIS=':',CBB=(0,(5,1,1,1)),CTPA=(0,(3,2)),MSSO=(0,(6,2)),EEMCR=(0,(4,1,1,1,1,1)),CHUANG=(0,(1,1)))
DC=['#6F7F90','#4C78A8','#0B5CAD','#8F5F00','#B8432B','#6B1010']
# Fig 1
# Shows: Reporting tree on one 64-node deployment: maps, x and y position across and up. Random labels give long links, curve-ordered labels short ones.
# Methods:
# 1. One simulated deployment of 64 nodes (seed 1, 500 m field) from the protocol engine.
# 2. Vertex labels were assigned at random or by the rank of each node on a Hilbert curve.
# 3. Lines join each node to the leader that it reports to; colour gives the hypercube dimension of the merge.
fig,ax=plt.subplots(1,2,figsize=(7.087,4.088),sharey=True)
for a,f,t in((ax[0],'random','Random labels'),(ax[1],'hphc','HPHC labels')):
    d=pd.read_csv(R+f'layout_{f}.csv').set_index('node'); s=d.loc[64]; tot=0
    for i,r in d.iloc[:64].iterrows():
        if r.parent>=0:
            p=d.loc[r.parent]; k=int(r.dim); a.plot([r.x,p.x],[r.y,p.y],color=DC[k],lw=2+.35*k,zorder=1+k); tot+=np.hypot(r.x-p.x,r.y-p.y)
        else: a.plot([r.x,s.x],[r.y,s.y],color='k',lw=1.6,ls=(0,(4,2)),zorder=9); root=r
    a.scatter(d.x[:64],d.y[:64],s=13,color='white',edgecolor='#333',lw=.8,zorder=10); a.scatter([root.x],[root.y],s=42,color='#0B5CAD',edgecolor='k',lw=.6,zorder=11); a.scatter([s.x],[s.y],s=60,marker='s',color='k',zorder=12,clip_on=False)
    a.set_title(t); a.set_aspect('equal'); a.set_xlim(-12,512); a.set_ylim(-14,512); a.set_xticks(range(0,501,125)); a.set_yticks(range(0,501,125)); a.set_xlabel('x (m)'); print(f,'tree length m',round(tot))
ax[0].set_ylabel('y (m)')
from matplotlib.lines import Line2D
h=[Line2D([],[],color=DC[k],lw=2+.35*k,label=f'dim {k}') for k in range(6)]+[Line2D([],[],marker='o',ls='',color='#0B5CAD',markeredgecolor='k',label='root'),Line2D([],[],marker='s',ls='',color='k',label='sink'),Line2D([],[],color='k',ls=(0,(4,2)),label='root to sink')]
fig.subplots_adjust(left=.085,right=.985,top=.93,bottom=.25,wspace=.08); fig.legend(handles=h,ncol=5,loc='lower center',bbox_to_anchor=(.53,0),columnspacing=1.2,handlelength=1.6)
for a,l in zip(ax,'ab'): panel_letter(a,l,dx=-.06,dy=1.03)
save(fig,'fig1_embedding')
# Fig 2
fig,ax=plt.subplots(1,2,figsize=(7.087,3.162),gridspec_kw=dict(width_ratios=[1,1.75]))
a=ax[0]; pos={v:((v&1)+.42*((v>>2)&1),((v>>1)&1)+.36*((v>>2)&1)) for v in range(8)}; g=[i^(i>>1) for i in range(8)]
for v in range(8):
    for b in range(3):
        w=v^(1<<b)
        if v<w: a.plot(*zip(pos[v],pos[w]),color='#767676',lw=1.2,zorder=1)
for i in range(7): a.annotate('',pos[g[i+1]],pos[g[i]],arrowprops=dict(arrowstyle='-|>',color='#0B5CAD',lw=2,shrinkA=9,shrinkB=9),zorder=2)
for i,v in enumerate(g): a.scatter(*pos[v],s=330,color='white',edgecolor='#0B5CAD',lw=1.2,zorder=3); a.text(*pos[v],format(v,'03b'),ha='center',va='center',fontsize=8,zorder=4)
a.set_xlim(-.2,1.62); a.set_ylim(-.2,1.56); a.axis('off')
b=ax[1]; cols=['#0B5CAD','#8F5F00','#A32A2A']; sty=['-','--',':']
for i in range(8):
    b.scatter(i,0,s=330,color='white',edgecolor='#0B5CAD',lw=1.2,zorder=3); b.text(i,0,format(g[i],'03b'),ha='center',va='center',fontsize=8,zorder=4); b.text(i,-.62,str(i),ha='center',va='center',fontsize=8)
inv={v:i for i,v in enumerate(g)}
for k in range(3):
    for i in range(8):
        j=inv[g[i]^(1<<k)]
        if i<j:
            t=np.linspace(0,np.pi,60); r=(j-i)/2; b.plot((i+j)/2+r*np.cos(t),.3+(.45*r+.25*0)*np.sin(t)*1.0,color=cols[k],ls=sty[k],lw=1.4)
for m,y in((2,-1.05),(4,-1.45),(8,-1.85)):
    for s0 in range(0,8,m): b.plot([s0-.3,s0+m-.7],[y,y],color='#555',lw=2.2,solid_capstyle='butt')
    b.text(-.55,y,f'$2^{{{int(np.log2(m))}}}$ blocks',ha='right',va='center',fontsize=8)
b.text(-.55,-.62,'rank',ha='right',va='center',fontsize=8); b.text(-.55,0,'label',ha='right',va='center',fontsize=8)
b.legend(handles=[Line2D([],[],color=cols[k],ls=sty[k],lw=1.4,label=f'dimension {k}') for k in range(3)],ncol=3,loc='upper center',bbox_to_anchor=(.55,1.05),columnspacing=1.2)
b.set_xlim(-2.1,7.5); b.set_ylim(-2.05,2.55); b.axis('off'); fig.subplots_adjust(left=.02,right=.995,top=.93,bottom=.02,wspace=.02)
fig.text(.012,.93,'A',fontsize=10,fontweight='bold'); fig.text(.375,.93,'B',fontsize=10,fontweight='bold'); save(fig,'fig2_gray')
def ci(x): return stats.t.ppf(.975,len(x)-1)*np.std(x,ddof=1)/len(x)**.5
# Fig 3 (protocol) helpers
from matplotlib.patches import FancyBboxPatch
def box(x,y,w,h,t,fc='white',ec='#444',lw=1,**k):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0,rounding_size=1.2',fc=fc,ec=ec,lw=lw,zorder=2)); ax.text(x+w/2,y+h/2,t,ha='center',va='center',fontsize=8,zorder=3,linespacing=1.25,**k)
def arr(p,q,c='#444',ls='-',cs=None): ax.annotate('',q,p,arrowprops=dict(arrowstyle='-|>',color=c,lw=1.3,ls=ls,shrinkA=0,shrinkB=0,connectionstyle=cs),zorder=4)
X=[30,56,82,107]; W=20.5
fig,ax=plt.subplots(figsize=(7.087,4.197)); ax.set_xlim(0,130); ax.set_ylim(0,77); ax.axis('off'); fig.subplots_adjust(0,0,1,1)
for y,h_,fc,t,s in((59,16,'#EAF1F9','Commissioning','once'),(39,16,'#F8F1E3','Leader election','every 20 rounds'),(19,16,'#EDF4EE','Data gathering','every round'),(1,14,'#FAECE8','Recovery','on missing ACKs')):
    ax.add_patch(FancyBboxPatch((1,y),128,h_,boxstyle='round,pad=0,rounding_size=1.5',fc=fc,ec='none',zorder=0)); ax.text(3,y+h_/2+1.7,t,fontsize=9,va='center'); ax.text(3,y+h_/2-2.3,s,fontsize=8,va='center',color='#444')
TX=[(61,12,('Node\nposition','Rank $i$ on the\nHilbert curve','Vertex label $g(i)$\nfrom Gray code','$d$ mirror\nneighbors\nstored')),(41,12,('Link estimates\nrefreshed','Leaders of paired\n$2^b$ blocks trade\nscores','Higher score\nleads the $2^{b+1}$\nblock','Loser stores\nparent, sets\nreport time $b$')),(21,12,('Leaves send\nfirst','Parents merge\nblocks for\n$b=0,\\ldots,d-1$','Root holds one\naggregate','Root sends\nto sink')),(2.5,11,('Parent silent\nafter 4 tries','Nearest neighbor\nover a dimension\n$c>b$','Merge at a node\nstill to report','Last resort:\nsend to sink'))]
for y,h_,ts in TX:
    for i,t in enumerate(ts): box(X[i],y,W,h_,t)
for y in(67,47,27,8):
    for i in range(3): arr((X[i]+W,y),(X[i+1],y))
for y0,y1,m in((61,53,57),(41,33,37)):
    ax.plot([X[3]+W/2,X[3]+W/2,X[0]+W/2],[y0,m,m],color='#444',lw=1.3,zorder=4); arr((X[0]+W/2,m),(X[0]+W/2,y1))
arr((X[1]+W/2,21),(X[0]+W/2,13.5),c='#A32A2A',ls='--'); save(fig,'fig3_protocol')
# Fig 4
Em=pd.read_csv(R+'embed.csv'); St=pd.read_csv(R+'steady.csv'); B=np.arange(8)
fig,ax=plt.subplots(1,2,figsize=(7.087,2.998)); a=ax[0]
for t,c,mk,ls,l in(('random','#B8432B','s','--','random labels'),('hilbert','#0B5CAD','o','-','HPHC labels')):
    z=Em.assign(b=Em.edge.str.extract(r'dim(\d)')[0].astype(float)).query("n==256 and tag==@t and b>=0").groupby('b').len
    a.errorbar(range(8),z.mean(),yerr=z.apply(ci),color=c,marker=mk,ms=4.5,ls=ls,lw=2.4,capsize=2,label=l); last=z
a.plot(B,last.mean().iloc[0]*np.sqrt(2.0**B),color='#666',ls=':',lw=1.3,label=r'$\propto 2^{b/2}$'); a.axhline(150,color='#6B6B6B',lw=.8); a.text(7.2,158,'nominal range',ha='right',va='bottom',fontsize=8,color='#555')
a.set_yscale('log'); a.set_yticks([50,100,200,500]); a.set_yticklabels(['50','100','200','500']); a.minorticks_off(); a.set_ylim(45,900); a.set_xticks(range(8)); a.set_xlabel('Hypercube dimension $b$'); a.set_ylabel('Mean neighbor distance (m)'); a.legend(loc='upper left',bbox_to_anchor=(0,1.17),ncol=3,columnspacing=.7,handlelength=1.3,handletextpad=.5,borderpad=0)
b=ax[1]
for t,c,mk,ls,l in(('randmap','#B8432B','s','--','random labels'),('base','#0B5CAD','o','-','HPHC labels')):
    z=St[(St.tag==t)&(St.proto=='HPHC')].groupby('n').frames; b.errorbar(z.mean().index,z.mean(),yerr=z.apply(ci),color=c,marker=mk,ms=4.5,ls=ls,lw=2.4,capsize=2); b.text(480,z.mean()[512]+(.28 if t=='base' else .12),l,color=c,va='bottom' if t=='base' else 'center',ha='right',fontsize=8.5)
b.set_xscale('log',base=2); b.set_xticks([64,128,256,512]); b.set_xticklabels(['64','128','256','512']); b.minorticks_off(); b.set_xlim(56,590); b.set_ylim(0,4.4); b.set_xlabel('Number of nodes $n$'); b.set_ylabel('Data frames per reading')
fig.subplots_adjust(left=.085,right=.985,top=.87,bottom=.165,wspace=.25); panel_letter(a,'a',dx=-.17,dy=1.1); panel_letter(b,'b',dx=-.12,dy=1.1); save(fig,'fig5_locality')
# Fig 5
fig,ax=plt.subplots(2,2,figsize=(7.087,5.451)); Lf=pd.read_csv(R+'life.csv')
for a,(df,m,yl) in zip(ax.flat,((St,'uJ','Energy per reading (µJ)'),(St,'lat','Collection latency (ms)'),(Lf,'fnd','First node death (rounds)'),(Lf,'t90','Coverage lifetime (rounds)'))):
    for k,p in enumerate(ORD[::-1]):
        z=df[(df.tag=='base')&(df.proto==p)].groupby('n')[m]; a.errorbar(z.mean().index*(1+.018*(k-4)),z.mean(),yerr=z.apply(ci),color=C[p],marker=M[p],ms=6.5 if p=='HPHC' else 5.2,ls=LS[p],lw=3.2 if p=='HPHC' else 2,capsize=2,label=NM.get(p,p),zorder=5 if p=='HPHC' else 3)
    a.set_xscale('log',base=2); a.set_xticks([64,128,256,512]); a.set_xticklabels(['64','128','256','512']); a.minorticks_off(); a.set_xlim(56,590); a.set_ylabel(yl); a.set_xlabel('Number of nodes $n$')
ax[0,1].set_yscale('log'); ax[0,1].set_yticks([200,500,1000,2000]); ax[0,1].set_yticklabels(['200','500','1000','2000']); ax[0,1].minorticks_off(); ax[0,0].set_ylim(480,790); ax[1,0].set_ylim(0,3100); ax[1,1].set_ylim(800,3500)
h,l=ax[0,0].get_legend_handles_labels(); fig.legend(h[::-1],l[::-1],ncol=5,loc='upper center',bbox_to_anchor=(.53,1.0),columnspacing=1.4); fig.subplots_adjust(left=.1,right=.99,top=.885,bottom=.09,wspace=.27,hspace=.33)
for a,l in zip(ax.flat,'abcd'): panel_letter(a,l,dx=-.18,dy=1.0)
save(fig,'fig6_scaling')
# Fig 6
F=pd.read_csv(R+'fail.csv'); fig,ax=plt.subplots(2,2,figsize=(7.087,5.451)); a=ax[0,0]; O=F[F.tag=='orig']
for p in ORD[::-1]:
    z=O[(O.proto==p)&(O.f==.3)][['r%d'%i for i in range(30)]].mean()*100; a.plot(np.arange(-5,25),z,color=C[p],ls=LS[p],lw=3.2 if p=='HPHC' else 2,marker=M[p],ms=3.5,markevery=3,label=NM.get(p,p),zorder=5 if p=='HPHC' else 3)
a.set_xlabel('Rounds after 30% of nodes fail'); a.set_ylabel('Readings delivered (%)'); a.set_ylim(-4,106); a.set_xlim(-5.5,24.5); a.set_xticks([-5,0,5,10,15,20])
for a,m,yl,sc,reco in((ax[0,1],'first','First-round delivery (%)',100,0),(ax[1,0],'first','First-round delivery (%)',100,1),(ax[1,1],'uJ','Energy per reading (µJ)',1,1)):
    for k,p in enumerate(ORD[::-1]):
        z=F[(F.proto==p)&(F.tag==('orig' if p=='HPHC' or not reco else 'rec'))].groupby('f')[m]; a.errorbar(z.mean().index*100+.35*(k-4),z.mean()*sc,yerr=z.apply(ci)*sc,color=C[p],marker=M[p],ms=6.5 if p=='HPHC' else 5.2,ls=LS[p],lw=3.2 if p=='HPHC' else 2,capsize=2,zorder=5 if p=='HPHC' else 3)
    a.set_xlabel('Nodes failed at once (%)'); a.set_ylabel(yl); a.set_xticks([10,20,30,40,50])
ax[0,1].set_ylim(-4,106); ax[1,0].set_ylim(74,102); ax[1,1].set_ylim(400,1750)
ax[0,1].set_title('Baselines as published'); ax[1,0].set_title('Baselines with direct-to-sink recovery'); ax[1,1].set_title('Baselines with direct-to-sink recovery'); ax[0,0].set_title('Baselines as published')
h,l=ax[0,0].get_legend_handles_labels(); fig.legend(h[::-1],l[::-1],ncol=5,loc='upper center',bbox_to_anchor=(.53,1.0),columnspacing=1.4); fig.subplots_adjust(left=.1,right=.99,top=.855,bottom=.09,wspace=.27,hspace=.45)
for a,l in zip(ax.flat,'abcd'): panel_letter(a,l,dx=-.18,dy=1.03)
save(fig,'fig7_failures')
# Fig 7
Nn=pd.read_csv(R+'raw_ns3.csv',header=None,names='k proto n L seed W pdr frames lat'.split())
fig,ax=plt.subplots(1,2,figsize=(7.087,3.380))
for a,m,yl,sc in((ax[0],'pdr','Delivery ratio (%)',100),(ax[1],'frames','Data frames per reading',1)):
    for k,p in enumerate(ORD[::-1]):
        z=Nn[(Nn.n==128)&(Nn.proto==p)&(Nn.seed<=10)].groupby('W')[m]; a.errorbar(np.arange(3)+.035*(k-4),z.mean()*sc,yerr=z.apply(ci)*sc,color=C[p],marker=M[p],ms=6.5 if p=='HPHC' else 5.2,ls=LS[p],lw=3.2 if p=='HPHC' else 2,capsize=2,label=NM.get(p,p),zorder=5 if p=='HPHC' else 3)
    a.set_xticks(range(3)); a.set_xticklabels(['0.25','1','4']); a.set_xlabel('Start window $w$ (s)'); a.set_ylabel(yl); a.set_xlim(-.2,2.2)
ax[0].set_ylim(60,102); ax[1].set_ylim(0,9.5)
h,l=ax[0].get_legend_handles_labels(); fig.legend(h[::-1],l[::-1],ncol=5,loc='upper center',bbox_to_anchor=(.53,1.0),columnspacing=1.4); fig.subplots_adjust(left=.09,right=.99,top=.78,bottom=.16,wspace=.22)
for a,l in zip(ax,'ab'): panel_letter(a,l,dx=-.13,dy=1.0)
save(fig,'fig9_ns3')

# Fig 4: length theorem against measurement
# Shows: Tree length divided by L sqrt(n): line plots, against node count and against position error, for four layouts, random labels, minimum spanning tree and the proven bound.
# Methods:
# 1. Node layouts were generated on a unit square: uniform, clustered, grid and diagonal line, 20 seeds each.
# 2. Nodes were ranked along a Hilbert curve; each merge was charged the largest distance between live nodes of its two halves, which exceeds the tree of any election.
# 3. Points show the largest of the 20 seeds and of two cases, no failures and 30% of nodes dead.
# 4. In the right panel each node's position was moved by up to the stated error before ranking, and lengths were measured at the true positions.
Bd=pd.read_csv(R+'bound.csv'); r6=6**.5; k0=r6*(2**.5+1); N2=[64,128,256,512,1024,2048,4096]
fig,ax=plt.subplots(1,2,figsize=(7.087,3.434)); a=ax[0]; PC=dict(uniform='#0B5CAD',cluster='#8F5F00',grid='#3A7547',line='#7450A3'); PM=dict(uniform='o',cluster='^',grid='s',line='D'); PL=dict(uniform='-',cluster='-.',grid='--',line=':')
e0=Bd[(Bd.eps==0)&Bd.n.isin(N2)]
a.plot(N2,[k0]*7,color='k',lw=1.6,label='bound (Theorem 2)')
z=e0[(e0.place=='uniform')&(e0.dead==0)].groupby('n').random.mean(); a.plot(z.index,z,color='#B8432B',marker='X',ms=4.5,ls=(0,(5,2)),lw=1.4,label='random labels, uniform')
for q_ in PC: z=e0[e0.place==q_].groupby('n').worst.max(); a.plot(z.index,z,color=PC[q_],marker=PM[q_],ms=4.5,ls=PL[q_],lw=1.4,label='HPHC, '+q_.replace('cluster','clustered'))
z=e0[(e0.place=='uniform')&(e0.dead==0)].groupby('n').mst.mean(); a.plot(z.index,z,color='#666',marker='v',ms=4,ls=(0,(1,1)),lw=1.3,label='minimum spanning tree, uniform')
a.set_xscale('log',base=2); a.set_xticks([64,256,1024,4096]); a.set_xticklabels(['64','256','1024','4096']); a.set_yscale('log'); a.set_yticks([.2,.5,1,2,5,10,20]); a.set_yticklabels(['0.2','0.5','1','2','5','10','20']); a.minorticks_off(); a.set_ylim(.18,50); a.set_xlabel('Number of nodes $n$'); a.set_ylabel(r'Tree length / ($L\sqrt{n}$)')
b=ax[1]; X_=np.linspace(0,8.4,20); b.plot(X_,k0+2*X_,color='k',lw=1.6)
for q_ in('uniform','cluster'): z=Bd[(Bd.place==q_)&(Bd.n==1024)&(Bd.dead==0)].groupby('eps').worst.max(); b.plot(z.index,z,color=PC[q_],marker=PM[q_],ms=4.5,ls=PL[q_],lw=1.4)
b.set_xlim(-.3,8.5); b.set_ylim(0,24); b.set_xlabel(r'Largest position error / ($L/\sqrt{n}$)'); b.set_ylabel(r'Tree length / ($L\sqrt{n}$)'); b.text(3.6,15.2,'bound (Theorem 3)',ha='right',va='center',fontsize=8.5)
h,l=a.get_legend_handles_labels(); fig.legend(h,l,ncol=4,loc='upper center',bbox_to_anchor=(.53,1.0),columnspacing=1.0,handlelength=1.9,fontsize=8); fig.subplots_adjust(left=.09,right=.985,top=.79,bottom=.15,wspace=.23)
for a_,l_ in zip(ax,'ab'): panel_letter(a_,l_,dx=-.15,dy=1.0)
save(fig,'fig4_bound')
# Fig 8: position errors in the full protocol
# Shows: Effect of position error at 256 nodes: line plots, RMS error across, energy, latency and first-round delivery up, for the six protocols that use positions.
# Methods:
# 1. Gaussian errors were added to the coordinates that each protocol sees; radio links kept the true positions.
# 2. Means and 95% confidence intervals over the same 30 deployments.
# 3. The dotted line shows HPHC with labels assigned at random.
fig,ax=plt.subplots(1,3,figsize=(7.087,3.216)); EE=[0,15,30,60,90,125,250]
for a,m in((ax[0],'uJ'),(ax[1],'lat')):
    for p in('CHUANG','EEMCR','MSSO','CBB','PEGASIS','HPHC'):
        z=[St[(St.tag==('base' if e==0 else f'pos{e}'))&(St.proto==p)&(St.n==256)][m] for e in EE]; a.errorbar(EE,[q.mean() for q in z],yerr=[ci(q) for q in z],color=C[p],marker=M[p],ms=5 if p=='HPHC' else 4,ls=LS[p],lw=3.2 if p=='HPHC' else 2,capsize=2,label=NM.get(p,p),zorder=5 if p=='HPHC' else 3)
    a.axhline(St[(St.tag=='randmap')&(St.n==256)][m].mean(),color='#0B5CAD',ls=':',lw=1.2,label='HPHC, random labels')
a=ax[2]; z=[F[(F.proto=='HPHC')&(F.f==.3)&(F.tag==('orig' if e==0 else f'pos{e}'))]['first']*100 for e in EE]; a.errorbar(EE,[q.mean() for q in z],yerr=[ci(q) for q in z],color=C['HPHC'],marker='o',ms=5,lw=2,capsize=2)
a.axhline(F[(F.tag=='randmap')&(F.f==.3)]['first'].mean()*100,color='#0B5CAD',ls=':',lw=1.2); a.set_ylim(90,102)
for a,yl in zip(ax,('Energy per reading (µJ)','Collection latency (ms)','First-round delivery (%)')): a.set_ylabel(yl,labelpad=2); a.set_xlabel('RMS error (m)'); a.set_xticks([0,60,125,250]); a.set_xlim(-10,260)
ax[0].set_ylim(400,1400); ax[1].set_ylim(0,2700)
h,l=ax[0].get_legend_handles_labels(); fig.legend(h[::-1],l[::-1],ncol=4,loc='upper center',bbox_to_anchor=(.53,1.0),columnspacing=1.6,handlelength=1.9,fontsize=8); fig.subplots_adjust(left=.085,right=.99,top=.785,bottom=.175,wspace=.42)
for a_,l_ in zip(ax,'abc'): panel_letter(a_,l_,dx=-.3,dy=1.03)
save(fig,'fig8_position')
