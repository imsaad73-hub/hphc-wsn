# independent transcription of the pseudocode on p. 1158 (sets and dicts, no shared code)
import subprocess,itertools
def run(pl,n,s):
    o=subprocess.run(['./length',pl,str(n),str(s),'x'],capture_output=True,text=True).stdout.splitlines(); P=[tuple(map(float,l.split())) for l in o[:n]]; cpp=list(map(int,o[n].split()))
    q=lambda a,b:(P[a][0]-P[b][0])**2+(P[a][1]-P[b][1])**2
    C=[(i,) for i in range(n)]
    while len(C)>1:
        def conn(a,b):
            return min((sum(q(a[x],b[x^t]) for x in range(len(a))),t) for t in range(len(a)))
        live=set(C); E={frozenset((a,b)):conn(a,b)+(a,b) for a,b in itertools.combinations(C,2)}; nxt=[]
        while live:
            if len(live)==1: c=live.pop(); nxt.append(tuple(v for v in c for _ in (0,1))); break
            for c in list(live):
                if not any(c in e for e in E):
                    for o_ in live-{c}: E[frozenset((c,o_))]=conn(c,o_)+(c,o_)
            while True:
                cand=[]
                for c in live:
                    r=[e for e in E if c in e]
                    if len(r)==1: cand.append(r[0])
                if not cand: break
                e=min(cand,key=lambda e:E[e][0]); w,t,a,b=E[e]; nxt.append(a+tuple(b[x^t] for x in range(len(b)))); live-={a,b}; E={k:v for k,v in E.items() if a not in k and b not in k}
            if E and all(any(c in e for e in E) for c in live): del E[max(E,key=lambda e:E[e][0])]
        C=nxt
    links=lambda B:{(k,frozenset((B[u],B[u^(1<<k)]))) for k in range(len(B).bit_length()-1) for u in range(len(B))}
    return links(C[0])==links(cpp)
r=[(pl,n,s,run(pl,n,s)) for pl in('uniform','cluster','line') for n in(6,11,16,23,32) for s in(1,2,3,4)]
print('labelled-link sets equal:',sum(x[-1] for x in r),'of',len(r),[x for x in r if not x[-1]])
