# Parses results/raw.csv into tidy tables and runs the paired Wilcoxon tests with Holm correction.
import pandas as pd, numpy as np
from scipy import stats
import os; R=os.path.join(os.path.dirname(os.path.abspath(__file__)),'results','')
S=[];Lf=[];F=[];Em=[]
for l in open(R+'raw.csv'):
    x=l.strip().split(',')
    if x[0]=='steady': S.append([x[1],x[2],int(x[3]),float(x[4]),int(x[5])]+[float(v) for v in x[6:]])
    elif x[0]=='life': Lf.append([x[1],x[2],int(x[3]),int(x[5])]+[float(v) for v in x[6:]])
    elif x[0]=='fail': F.append([x[1],x[2],int(x[3]),int(x[5]),float(x[6])]+[float(v) for v in x[7:]])
    elif x[0]=='embed': Em.append([x[1],int(x[2]),int(x[3]),x[4]]+[float(v) for v in x[5:]])
S=pd.DataFrame(S,columns='tag proto n L seed deg pdr uJ frames lat ctrl cv maxmean fan tried'.split())
Lf=pd.DataFrame(Lf,columns='tag proto n seed fnd t90 pdr'.split())
F=pd.DataFrame(F,columns='tag proto n seed f before first trans after reach uJ'.split()+['r%d'%i for i in range(30)])
Em=pd.DataFrame(Em,columns='tag n seed edge len etx direct'.split())
for d,nm in((S,'steady'),(Lf,'life'),(F,'fail'),(Em,'embed')): d.to_csv(R+nm+'.csv',index=False); print(nm,len(d))
pd.set_option('display.width',220); pd.set_option('display.max_rows',300)
print(S[S.tag=='base'].groupby(['n','proto'])[['deg','pdr','uJ','frames','lat','cv','maxmean','fan','tried']].mean().round(3).to_string())
print(Lf[Lf.tag=='base'].groupby(['n','proto'])[['fnd','t90','pdr']].mean().round(3).to_string())
print(F.groupby(['f','tag','proto'])[['before','first','trans','after','reach','uJ']].mean().round(3).to_string())
print(Em.groupby(['tag','n','edge'])[['len','etx','direct']].mean().round(3).to_string())
for t in ('randmap','noenergy','noposition','nofallback','sigma2','sigma6','epoch10','epoch40','epoch80','dense','sparse','anyn','pos15','pos30','pos60','pos90','pos125','pos250'):
    a=S[S.tag==t].groupby(['n','proto'])[['pdr','uJ','frames','lat','cv']].mean().round(3); b=Lf[Lf.tag==t].groupby(['n','proto'])[['fnd','t90']].mean().round(0); print(t); print(a.join(b).to_string())
S=[]
for l in open(R+'raw.csv'):
    x=l.strip().split(',')
    if x[0]=='steady': S.append([x[1],x[2],int(x[3]),float(x[4]),int(x[5])]+[float(v) for v in x[6:]])
S=pd.DataFrame(S,columns='tag proto n L seed deg pdr uJ frames lat ctrl cv maxmean fan tried'.split()); S.to_csv(R+'steady.csv',index=False)
B=['LEACH','HEED','PEGASIS','CBB','CTPA','MSSO','EEMCR','CHUANG']
rows=[]
def cmp(df,m,cond,lab,tagb=None):
    a=df[(df.proto=='HPHC')].set_index('seed')[m]
    for p in B:
        b=df[df.proto==p].set_index('seed')[m]; i=a.index.intersection(b.index); d=a[i]-b[i]
        if (d==0).all(): pv=1.0
        else: pv=stats.wilcoxon(a[i],b[i]).pvalue
        h=stats.t.ppf(.975,len(i)-1)*d.std()/len(i)**.5
        rows.append([lab,cond,p,len(i),a[i].mean(),b[i].mean(),d.mean(),h,100*d.mean()/b[i].mean(),pv])
rows.clear()
for n in (64,128,256,512):
    for m in('uJ','lat'): cmp(S[(S.tag=='base')&(S.n==n)],m,n,m)
    for m in('fnd','t90'): cmp(Lf[(Lf.tag=='base')&(Lf.n==n)],m,n,m)
for f in (.1,.2,.3,.4,.5):
    for t in('orig','rec'):
        q=F[(F.f==f)&(((F.tag==t)&(F.proto!='HPHC'))|((F.proto=='HPHC')&(F.tag=='orig')))]
        for m in('first','trans','uJ'): cmp(q,m,f'{f}/{t}','F_'+m)
AR=F[F.tag.isin(['area','arearec'])&(F.reach>0)] # deployments in which the area cut the sink off from every survivor are left out: no protocol can deliver there
for t in('area','arearec'):
    q=AR[((AR.tag==t)&(AR.proto!='HPHC'))|((AR.proto=='HPHC')&(AR.tag=='area'))]
    for m in('first','trans','uJ'): cmp(q,m,t,'A_'+m)
T=pd.DataFrame(rows,columns='metric cond base n hphc other diff ci95 pct p'.split())
o=T.p.sort_values().index; m=len(T); T.loc[o,'p_holm']=np.minimum(1,np.maximum.accumulate((T.p[o].values*(m-np.arange(m))))); T.to_csv(R+'paired_tests.csv',index=False)
print(m); print(T[~T.metric.str.startswith('F_uJ')].drop(columns=['n','p']).round({'hphc':3,'other':3,'diff':3,'ci95':3,'pct':1,'p_holm':5}).iloc[:80].to_string())
print(T[T.metric.isin(['F_first','F_trans'])].drop(columns=['n','p']).round(4)[lambda d:d.cond.str.contains('rec')].to_string())
print(S[S.tag=='randmap'].groupby('n')[['uJ','frames','lat']].mean().round(2))
print(T.p.min())
Bd=pd.read_csv(R+'raw_bound.csv',header=None,names='place n seed dead eps elect worst random mst'.split()); Bd.to_csv(R+'bound.csv',index=False)
d=np.ceil(np.log2(Bd.n)); full=np.log2(Bd.n)%1==0; Bd['bound']=np.sqrt(6)*(np.sqrt(2)+1+np.where(full,0,d/np.sqrt(2*Bd.n)))+2*Bd.eps
print('theorem check: runs',len(Bd),'violations',int((Bd.worst>Bd.bound).sum()),'largest worst/bound',round((Bd.worst/Bd.bound).max(),3)); print(Bd.groupby(['place','n','eps'])[['elect','worst','random','mst','bound']].max().round(3).to_string())

Lg=pd.read_csv(R+'raw_length.csv',header=None,names='place n seed hphc hphc_worst chuang chuang_worst chuang_own'.split()); Lg.to_csv(R+'length.csv',index=False); print(Lg.groupby(['place','n']).mean().drop(columns='seed').round(3).to_string()); print('length: runs',len(Lg),'largest worst case',Lg.hphc_worst.max(),Lg.chuang_worst.max())
