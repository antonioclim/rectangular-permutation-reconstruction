"""Independent adversarial regression probes for noiseless results, not a proof assistant.
No import of the historical noiseless implementations. See the accompanying article for the analytic arguments.
"""
import itertools as it, json,random
from collections import Counter
from robust_rpr import observe

def adjacent(a,b,n):return (a-b)%n in (1,n-1)
def switch(n,u,v):
    z={}
    for i,si in ((u,1),((u-1)%n,-1)):
        for j,sj in ((v,1),((v-1)%n,-1)):z[i,j]=si*sj
    return z

def witness(n,x,y,sgn):
    D=Counter(switch(n,*x))
    for k,v in switch(n,*y).items():D[k]+=sgn*v
    D={k:v for k,v in D.items() if v}
    assert D and all(abs(v)==1 for v in D.values())
    p=[None]*n;q=[None]*n; cp=set();cq=set()
    for (i,j),v in D.items():
        a,cc=(p,cp) if v==1 else (q,cq)
        assert a[i] is None and j not in cc
        a[i]=j;cc.add(j)
    assert cp==cq and [i for i in range(n) if p[i] is None]==[i for i in range(n) if q[i] is None]
    for i,j in zip([i for i in range(n) if p[i] is None],sorted(set(range(n))-cp)):p[i]=q[i]=j
    assert p!=q and sorted(p)==sorted(q)==list(range(n))
    return p,q

def obstructions(x,y,n):
    u,v=x;a,b=y
    if u==a and adjacent(v,b,n) or v==b and adjacent(u,a,n):return 1
    if u!=a and v!=b and not adjacent(u,a,n) and not adjacent(v,b,n):return 2
    if u!=a and v!=b and adjacent(u,a,n) and adjacent(v,b,n):return 3
    return 0
cnt=Counter()
for n in range(3,11):
    for a,b in it.combinations(range(n),2):
        for c,d in it.combinations(range(n),2):
            X=list(it.product((a,b),(c,d)));Q=[(a,b,c,d)]
            for x,y in it.combinations(X,2):
                typ=obstructions(x,y,n)
                if typ:
                    p,q=witness(n,x,y,1 if typ==1 else -1)
                    assert observe(p,Q)==observe(q,Q)
                    cnt[f'private_type_{typ}']+=1
            for Z in it.combinations(X,3):
                assert any(obstructions(x,y,n) for x,y in it.combinations(Z,2));cnt['private_triples']+=1

def bfamily(n):
    s=n//3; groups=[list(range(i,3*s,s)) for i in range(s)];groups[0]+=list(range(3*s,n))
    return sorted(e for g in groups for e in zip(g,g[1:]))
def odd_refinement(n):
    s=n//3;m=n//2;B=bfamily(n);J=(s,2*s);K=(0,3*s-1)
    cuts=[i for i in range(n) if i not in (0,s,3*s-1)];L=len(cuts)//2;S=list(zip(cuts[:L],cuts[L:]));BB=[b for b in B if b!=J]
    Q=[(t,t+m,*b) for t in range(m-1) for b in B]+[(m-1,2*m-1,*b) for b in BB]+[(m-1,2*m,*b) for b in (J,K)]+[(2*m-1,2*m,*b) for b in S]
    return Q,BB,S,J,K

def T(v,E):return tuple(sum(v[a:b]) for a,b in E)
def pair(n,p,m):return tuple(int(i==p)-int(i==m) for i in range(n))
def add(*v):return tuple(sum(a) for a in zip(*v))
def neg(v):return tuple(-a for a in v)
res=[]
for n in range(7,126,2):
    s=n//3;m=n//2
    if n%3==0:continue
    Q,BB,S,J,K=odd_refinement(n);zero=(0,)*n; C=(J,K)
    assert len(Q)==len(set(Q))==m*(n-s)+m
    A=add(pair(n,n-1,0),pair(n,s-1,s));B=add(pair(n,2*s-1,2*s),pair(n,3*s-1,n-1))
    assert T(A,BB)==T(B,BB)==(0,)*len(BB) and T(A,[J])==(-1,) and T(B,[J])==(1,)
    # Direct code separation of the exceptional pairs.
    codes=[tuple(a<=i<b for a,b in S+C) for i in range(n)] if isinstance(S,tuple) else [tuple(a<=i<b for a,b in S+list(C)) for i in range(n)]
    assert len(set(codes))==n
    cnt['combined_code_orders']+=1
    # Complete local residual patterns after u+v in {A,B,-A,-B}.
    # Negation symmetry includes the negative cases; explicitly test all four.
    for target in (A,B,neg(A),neg(B)):
        P=[i for i,v in enumerate(target) if v==1];N=[i for i,v in enumerate(target) if v==-1]
        for up,un in it.product(P,N):
            u=pair(n,up,un); vp=next(i for i in P if i!=up);vn=next(i for i in N if i!=un);v=pair(n,vp,vn)
            assert add(u,v)==target
            pairs=[(zero,neg(v)),(neg(v),zero)]
            for x in range(n):
                if x not in P+N:
                    w=pair(n,vn,x);z=pair(n,x,vp);pairs.extend([(w,z),(z,w)])
            for w,z in pairs:
                assert add(v,w,z)==zero
                assert any(T(add(u,neg(z)),C)) or any(T(w,S))
                cnt['residual_patterns']+=1
    if n==7:
        ss={tuple(observe(p,Q)) for p in it.permutations(range(n))};assert len(ss)==5040
        cnt['order7_signatures']=len(ss)
    # bounded direct deficient kernel corroboration: all component binary cuts.
    if s<=12:
        groups=[{i} for i in range(n)]
        def locate(i):return next(g for g in groups if i in g)
        for a,b in BB:
            x,y=locate(a),locate(b)
            if x is not y:groups.remove(x);groups.remove(y);groups.append(x|y)
        groups.sort(key=min)
        small=set()
        for mask in range(1,1<<(len(groups)-1)):
            U=set().union(*(g for i,g in enumerate(groups[1:]) if mask>>i&1));diff=tuple(int(i+1 in U)-int(i in U) for i in range(n-1))+(int(0 in U)-int(n-1 in U),)
            if sum(v!=0 for v in diff)<=4:small.update((diff,neg(diff)))
            cnt['deficient_binary_cuts']+=1
        assert small=={A,B,neg(A),neg(B)},(n,small)
# Independently re-evaluate the exact stated counterexamples.
cases=[(6,[(0,2),(1,4),(3,5)],[(0,2),(2,4),(1,3),(3,5)],(0,1,5,3,4,2),(1,0,2,4,3,5)),(6,[(0,3),(1,4),(2,5)],[(0,1),(1,3),(2,4),(4,5)],(0,1,2,4,5,3),(0,2,1,4,3,5)),(4,[(0,2),(1,3)],[(0,2),(1,3)],(0,1,3,2),(1,0,2,3))]
for n,A,B,p,q in cases:
    Q=[(*a,*b) for a in A for b in B];assert p!=q and observe(p,Q)==observe(q,Q);cnt['negative_controls']+=1
# Reimplement M5's median decoder, no reuse of prior implementation.
def decode_m5(n,Y):
    m=n//2;s=n//3;Y=Y+[[s-a for a in Y[0]]];p=[None]*n
    for t in range(m):
        w=[b-a for a,b in zip(Y[t],Y[t+1])];w += [-w[i]-w[i+s] for i in range(s)]
        ds=[w[(i+1)%n]-w[i] for i in range(n)];v=[0]*n
        for i in range(s):
            a=[0,ds[i],ds[i]+ds[i+s]];med=sorted(a)[1]
            for j in range(3):v[i+j*s]=a[j]-med
        assert sorted(v)==[-1]+[0]*(n-2)+[1];p[t]=v.index(-1);p[t+m]=v.index(1)
    return tuple(p)
R=random.Random(9206)
for n in (6,12,18,60):
    s=n//3;m=n//2;Q=[(t,t+m,j,j+s) for t in range(m) for j in range(2*s)]
    Ps=it.permutations(range(n)) if n==6 else (R.sample(range(n),n) for _ in range(25))
    for p in Ps:
        y=observe(p,Q);Y=[y[t*2*s:(t+1)*2*s] for t in range(m)]
        assert decode_m5(n,Y)==tuple(p);cnt['median_decoder_cases']+=1
print(json.dumps(dict(status='PASS',counts=dict(cnt),scope='Direct corroboration, not a formal proof or independent human review.'),indent=2))
