# Independent check of Theorems 1-4, written from the text of the paper and sharing no code with src/.
# Exhaustive for small cases, adversarial search for larger ones. Runs in about 10 s; needs numpy.

import numpy as np, itertools, random, math, time
t0=time.time()
g=lambda i:i^(i>>1)
# ---------- Theorem 1
bad=0
for d in range(1,11):
    N=1<<d; inv={g(i):i for i in range(N)}; tot=0; assert len(inv)==N
    for b in range(d):
        for m in range(N>>b):
            L=[g(r) for r in range(m<<b,(m+1)<<b)]; bad+= len({x>>b for x in L})!=1 or len({x&((1<<b)-1) for x in L})!=1<<b
        for i in range(N):
            j=inv[g(i)^(1<<b)]; S=1<<(b+1); bad+= not(j//S==i//S and j%S==S-1-i%S); tot+=abs(i-j)
    bad+= tot//2!=(1<<(d-1))*(N-1)
print('T1 a,b,c-total violations d<=10:',bad)
for d in (2,3,4):   # exact minimum over ALL labelings, by dynamic programming over vertex subsets (sum of cuts)
    N=1<<d; cut=[0]*(1<<N); f=[10**9]*(1<<N); f[0]=0; nb=[sum(1<<(v^(1<<b)) for b in range(d)) for v in range(N)]
    for s in range(1,1<<N):
        v=(s&-s).bit_length()-1; r=s^(1<<v); cut[s]=cut[r]+d-2*bin(nb[v]&r).count('1')
        f[s]=cut[s]+min(f[s^(1<<v)] for v in range(N) if s>>v&1)
    print('T1c d',d,'exact minimum',f[-1],'Gray total',(1<<(d-1))*(N-1))
# ---------- Hilbert constant (own recursive construction, not the simulator's)
def hil(k):
    P=np.array([[0.,0.]])
    for _ in range(k):
        a=P[:,::-1]/2; b=P/2+[0,.5]; c=P/2+[.5,.5]; e=np.stack([1-P[:,1]/2-2.0**-(_+1),.5-P[:,0]/2-2.0**-(_+1)],1); P=np.concatenate([a,b,c,e])
    return P
for k in (3,5,6,7):
    P=hil(k); assert np.allclose(np.abs(np.diff(P,axis=0)).sum(1),2.0**-k); best=0
    for s in range(1,len(P)): best=max(best,((P[s:]-P[:-s])**2).sum(1).max()/(s/len(P)))
    print('Hilbert order',k,'max squared distance / parameter gap',round(best,4))
# ---------- Theorem 2: count of merges, series
w=0;w2=0
for n in range(2,5000):
    d=math.ceil(math.log2(n)); s=0
    for b in range(d):
        S=1<<(b+1); M=n//S+(n%S>S//2); w+= M>n/S+.5+1e-12 or (n==1<<d and M!=n//S); s+=math.sqrt(M)
    B=(2**.5+1)*n**.5+(0 if n==1<<d else d/2**.5); w2=max(w2,s/B)
print('T2 merge-count violations n<5000:',w,'| largest (sum of sqrt M_b)/(bracket):',round(w2,4))
print('time',round(time.time()-t0,1))



t0=time.time(); rng=np.random.default_rng(1); K=9; HP=hil(K)+2.0**-(K+1); NC=len(HP)   # cell centres in curve order, all inside the unit square
def worst(p,n):  # largest possible tree length over all elections: farthest pair of each merge
    d=math.ceil(math.log2(n)); s=0
    for b in range(d):
        S=1<<(b+1)
        for o in range(0,n,S):
            A=p[o:o+S//2];B=p[o+S//2:min(n,o+S)]
            if len(B): s+=np.sqrt(((A[:,None]-B[None])**2).sum(2).max())
    return s
def bound(n): d=math.ceil(math.log2(n)); return 6**.5*((2**.5+1)*n**.5+(0 if n==1<<d else d/2**.5))
top=0
for n in (2,3,5,8,13,16,33,64):          # hill climbing: move nodes along the curve to MAXIMISE length / bound
    b_=0
    for rs in range(4):
        t=np.sort(rng.integers(0,NC,n)); v=worst(HP[t],n); st=NC/n
        for it in range(2500):
            u=t.copy(); i=rng.integers(n); u[i]=np.clip(u[i]+int(rng.normal()*st),0,NC-1); u.sort(); x=worst(HP[u],n)
            if x>=v: t,v=u,x
            st=max(2,st*.9985)
        b_=max(b_,v/bound(n))
    top=max(top,b_); print('T2 adversarial n',n,'length/bound',round(b_,3))
print('T2 largest ratio found',round(top,3))
# T3: errors chosen adversarially: estimate = p, true = p moved eps away from its merge partner
v3=0
for _ in range(400):
    n=int(rng.integers(2,200)); e=float(rng.choice([.01,.05,.2]))*3/n**.5; est=HP[np.sort(rng.integers(0,NC,n))]
    a=rng.uniform(0,2*np.pi,n); tr=np.clip(est+e*np.stack([np.cos(a),np.sin(a)],1),0,1); v3+= worst(tr,n)>bound(n)+2*e*(n-1)+1e-9
print('T3 violations in 400:',v3)
# ---------- Theorem 4: written from Algorithms 1 and 2
def run(n,alive_e,dead,score,cost,trace):
    d=math.ceil(math.log2(n)); par={};ell={}; lead=[r if r<n else None for r in range(1<<d)]
    for b in range(d):
        nl=[]
        for k in range(0,len(lead),2):
            x,y=lead[k],lead[k+1]
            if x is not None and y is not None:
                w_,l_=(x,y) if score[x]>=score[y] else (y,x); par[l_]=w_;ell[l_]=b;nl.append(w_)
            else: nl.append(x if x is not None else y)
        lead=nl
    root=lead[0]; ell[root]=d; inv={g(i):i for i in range(1<<d)}; live=[u for u in range(n) if u not in dead]
    hold={u:[u] for u in live}; sink=[]; silent=set(); mx=0; done=set()
    for b in range(d):
        for u0 in [u for u in live if ell[u]==b]:
            D=hold[u0]; hold[u0]=[]; done.add(u0); u=u0;k=0;c=0;at=False
            while not at and ell[u]<=b:
                if (u,par[u]) not in silent and par[u] not in dead: u=par[u];c+=1
                else:
                    silent.add((u,par[u]));k+=1; M=[inv[g(u)^(1<<q)] for q in range(b+1,d)]; M=sorted([m for m in M if m<n and cost[u][m]<cost[u][n]],key=lambda m:cost[u][m]); m=next((m for m in M if m not in dead),None)
                    if k<=d and m is not None: u=m;c+=1
                    else: sink+=D;c+=1;at=True
            mx=max(mx,c)
            if not at:
                assert u not in done or ell[u]>b; assert ell[u]>b; assert u not in done,'merged into a node that already reported'; hold[u]+=D
    if root in hold: sink+=hold[root]
    return sorted(sink)==live,mx,d
tot=0;fail=0;rat=0
for n in range(2,11):                     # every failure set
    for rep in range(6 if n>8 else 25):
        sc=rng.random(n).tolist(); C=rng.random((n,n+1)).tolist()
        for m in range(1<<n):
            ok,mx,d=run(n,None,{i for i in range(n) if m>>i&1},sc,C,None); tot+=1; fail+=not ok; rat=max(rat,mx/(d*(d+1)+1))
for _ in range(4000):
    n=int(rng.integers(11,140)); dead=set(np.nonzero(rng.random(n)<rng.choice([.1,.3,.5,.8]))[0].tolist()); ok,mx,d=run(n,None,dead,rng.random(n).tolist(),rng.random((n,n+1)).tolist(),None); tot+=1;fail+=not ok;rat=max(rat,mx/(d*(d+1)+1))
print('T4 runs',tot,'lost or duplicated readings',fail,'| largest transfers / (d(d+1)+1):',round(rat,3)); print('time',round(time.time()-t0,1))


# ---------- Lemma 1: computer-assisted proof that |H(s)-H(t)|^2 <= C|s-t| (unit square) with C <= 6.0005, in exact integers.
# Take the largest m for which H(s), H(t) lie in one or in two consecutive level-m cells. At level m+1 their cells are then not
# consecutive, so |s-t| >= 4^-(m+1). Up to symmetry only three types of consecutive cell pairs occur, at every level. Each pair is
# refined k more levels. For subcells i<j the squared distance is at most (|dx|+1)^2+(|dy|+1)^2 and the parameter gap at least j-i-1.
def cells(k):
    P=np.zeros((1,2),np.int64)
    for j in range(k):
        n=1<<j; x,y=P[:,0],P[:,1]; P=np.concatenate([np.stack([y,x],1),np.stack([x,y+n],1),np.stack([x+n,y+n],1),np.stack([2*n-1-y,n-1-x],1)])
    return P
def shape(Q):
    out=[]
    for R in (Q,Q[::-1]):
        for a in (1,-1):
            for b in (1,-1):
                for s in (0,1):
                    W=(R[:,::-1] if s else R)*np.array([a,b]); out.append((W-W.min(0)).astype(np.int16).tobytes())
    return min(out)
def pairs(m,k):
    P=cells(m+k); q=4**k; T={}
    for i in range(4**m-1): Q=P[i*q:(i+2)*q]; T.setdefault(shape(Q),Q)
    return T
S2,S3=set(pairs(2,2)),set(pairs(3,2)); print('L1 pair types at levels 2 and 3:',len(S2),len(S3),'| no new type:',S3==S2)
best=0
for Q in pairs(3,7).values():
    X,Y=Q[:,0].astype(np.int32),Q[:,1].astype(np.int32)
    for D in range(4**6-1,len(Q)): best=max(best,int(((np.abs(X[D:]-X[:-D])+1)**2+(np.abs(Y[D:]-Y[:-D])+1)**2).max())/(D-1))
print('L1 proven upper bound on C:',round(best,5))
