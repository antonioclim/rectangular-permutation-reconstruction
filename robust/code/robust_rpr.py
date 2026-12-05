"""Ordinary half-open interval rectangles, integer substitution errors.
No external dependency; design uses the classical Harary construction.
"""
from collections import Counter, deque
from itertools import combinations

class DecodeError(ValueError):
    pass

def harary(n,d):
    if n<3 or not 2<=d<n: raise ValueError('require n>=3, 2<=d<n')
    E={tuple(sorted((i,(i+j)%n))) for i in range(n) for j in range(1,d//2+1)}
    if d%2:
        m=n//2
        E.update((i,i+m) for i in range(m+(n%2)))
    E=sorted(E)
    assert len(E)==(n*d+1)//2 and all(0<=a<b<n for a,b in E)
    return E

def windows(n):
    m=n//2
    return [(t,t+m) for t in range((n+1)//2)]

def design(n,d):
    return [(*a,*b) for a in windows(n) for b in harary(n,d)]

def observe(p,Q):
    if sorted(p)!=list(range(len(p))): raise ValueError('not a permutation')
    return [sum(c<=p[i]<b for i in range(a,z)) for a,z,c,b in Q]

def cut_size(E,S):
    return sum((a in S)!=(b in S) for a,b in E)

def restricted_cut(n,E,t=1):
    """Exhaustive cut oracle; for general n use enumeration by <=4t transitions.
    Here used only at small n. Fix vertex 0 outside to avoid complements."""
    best=None
    for bits in range(1,1<<(n-1)):
        S={i+1 for i in range(n-1) if bits>>i&1}
        if sum((i in S)!=((i-1)%n in S) for i in range(n))<=4*t:
            cand=(cut_size(E,S),tuple(sorted(S)))
            if best is None or cand<best: best=cand
    return best

def path_pack(n,E,target,k):
    """Unit-capacity undirected integral flow; signed net f(u,v) in [-1,1].
    Augment in residual graph then decompose into edge-disjoint paths."""
    adj=[[] for _ in range(n)]
    for a,b in E: adj[a].append(b); adj[b].append(a)
    f={(a,b):0 for a,b in E}|{(b,a):0 for a,b in E}
    def path(ok):
        prev={0:None}; q=deque([0])
        while q and target not in prev:
            u=q.popleft()
            for v in adj[u]:
                if v not in prev and ok(u,v): prev[v]=u; q.append(v)
        if target not in prev: return None
        p=[target]
        while p[-1]!=0: p.append(prev[p[-1]])
        return p[::-1]
    for _ in range(k):
        p=path(lambda u,v:f[u,v]<1)
        if p is None: raise DecodeError('insufficient surviving edge connectivity')
        for u,v in zip(p,p[1:]): f[u,v]+=1; f[v,u]-=1
    paths=[]
    for _ in range(k):
        p=path(lambda u,v:f[u,v]>0)
        if p is None: raise AssertionError('flow decomposition failed')
        for u,v in zip(p,p[1:]): f[u,v]-=1; f[v,u]+=1
        paths.append(p)
    assert len({tuple(sorted((u,v))) for p in paths for u,v in zip(p,p[1:])})==sum(len(p)-1 for p in paths)
    return paths

def recover_block(n,E,y,e,m):
    present={edge:z for edge,z in zip(E,y) if z is not None}
    edges=list(present); F=[0]*n
    for j in range(1,n):
        paths=path_pack(n,edges,j,2*e+1)
        sums=[]
        for p in paths:
            sums.append(sum(present[min(u,v),max(u,v)]*(1 if u<v else -1) for u,v in zip(p,p[1:])))
        val,count=Counter(sums).most_common(1)[0]
        if count<=e: raise DecodeError('no strict majority')
        F[j]=val
    F.append(m)
    x=[F[i+1]-F[i] for i in range(n)]
    if any(v not in (0,1) for v in x) or sum(x)!=m: raise DecodeError('invalid row-window counts')
    return x

def decode(n,d,y,e=0,s=0):
    """Correct any <=e integer substitutions and <=s erasures (None), 2e+s<d.
    A successful return outside that radius need not recover the transmitted word.
    """
    if not all(type(v) is int for v in (n,d,e,s)) or e<0 or s<0 or 2*e+s>=d:
        raise ValueError('invalid certified error/erasure budget')
    E=harary(n,d); A=windows(n); m=n//2; L=len(E)
    if len(y)!=len(A)*L or any(v is not None and type(v) is not int for v in y): raise ValueError('invalid observations')
    if y.count(None)>s: raise DecodeError('too many erasures')
    V=[recover_block(n,E,y[t*L:(t+1)*L],e,m) for t in range(len(A))]
    if n%2==0: V.append([1-v for v in V[0]])
    p=[None]*n
    for t in range(m):
        delta=[b-a for a,b in zip(V[t],V[t+1])]
        if sorted(delta)!=[-1]+[0]*(n-2)+[1]: raise DecodeError('invalid window difference')
        p[t]=delta.index(-1); p[t+m]=delta.index(1)
    if n%2:
        missing=set(range(n))-set(p[:-1])
        if len(missing)!=1: raise DecodeError('invalid paired rows')
        p[-1]=missing.pop()
    if sorted(p)!=list(range(n)): raise DecodeError('not a recovered permutation')
    z=observe(p,design(n,d))
    if sum(a is not None and a!=b for a,b in zip(y,z))>e: raise DecodeError('distance budget exceeded')
    return tuple(p)

def min_distance_witness(n,d):
    """Adjacent switch at row cut 0 and a minimum-degree column cut.
    For the odd half-window design, choose a row cut of degree one."""
    A=windows(n); E=harary(n,d)
    rd=Counter(v for a in A for v in a); cd=Counter(v for a in E for v in a)
    u=min(rd,key=rd.get); v=min(cd,key=cd.get)
    r=[(u-1)%n,u]; c=[(v-1)%n,v]
    p=[None]*n; p[r[0]],p[r[1]]=c
    for i,j in zip([i for i in range(n) if i not in r],[j for j in range(n) if j not in c]): p[i]=j
    q=p.copy(); q[r[0]],q[r[1]]=q[r[1]],q[r[0]]
    return tuple(p),tuple(q)

def pair_signature(i,j,E):
    """Signature of e_j-e_i (negative at i, positive at j)."""
    return [int(a<=j<b)-int(a<=i<b) for a,b in E]

def decode_pairs(n,E,y,e=0,s=0):
    """General half-window decoder; caller must ensure kappa_4(G)>2e+s.
    Uses no connectedness assumption. Explicit exhaustive signed-pair search,
    polynomial in n and number of edges. Validates the final word.
    """
    if n<3 or e<0 or s<0 or not all(type(v) is int for v in (n,e,s)):
        raise ValueError('invalid parameters')
    if E!=sorted(set(E)) or not all(0<=a<b<n for a,b in E): raise ValueError('invalid graph')
    A=windows(n); L=len(E);m=n//2
    if not L or len(y)!=len(A)*L or any(v is not None and type(v) is not int for v in y): raise ValueError('invalid observations')
    if y.count(None)>s:raise DecodeError('too many erasures')
    Y=[y[t*L:(t+1)*L] for t in range(len(A))]
    if n%2==0: Y.append([None if z is None else b-a-z for (a,b),z in zip(E,Y[0])])
    P=[None]*n
    for t in range(m):
        W=[None if a is None or b is None else b-a for a,b in zip(Y[t],Y[t+1])]
        cand=[]
        for i in range(n):
            for j in range(n):
                if i==j: continue
                if sum(x is not None and x!=z for x,z in zip(W,pair_signature(i,j,E)))<=e:
                    cand.append((i,j))
        if len(cand)!=1: raise DecodeError('signed pair not uniquely decoded')
        P[t],P[t+m]=cand[0]
    if n%2:
        missing=set(range(n))-set(P[:-1])
        if len(missing)!=1: raise DecodeError('invalid paired rows')
        P[-1]=missing.pop()
    if sorted(P)!=list(range(n)): raise DecodeError('not a recovered permutation')
    Q=[(*a,*b) for a in A for b in E]; Z=observe(P,Q)
    if sum(a is not None and a!=b for a,b in zip(y,Z))>e: raise DecodeError('distance budget exceeded')
    return tuple(P)

def restricted_cut_polynomial(n,E,t=1):
    """Enumerate transition sets (one representative of each complementary cut).
    O(sum_{h<=min(2t,n//2)} binom(n,2h)*(n+|E|)); polynomial for fixed t.
    """
    if n<3 or t<1:raise ValueError('invalid n,t')
    best=None
    for h in range(1,min(2*t,n//2)+1):
        for T in combinations(range(n),2*h):
            X=set(T);b=[False]*n
            for i in range(1,n):b[i]=b[i-1]^(i in X)
            assert (b[-1]!=b[0])==(0 in X)
            S=tuple(i for i in range(n) if b[i]);score=sum(b[a]!=b[z] for a,z in E)
            cand=(score,S)
            if best is None or cand<best:best=cand
    return best

def cut_witness(n,S):
    """For even n>=4 and a nontrivial cut with 2 or 4 cycle transitions,
    realise its graph cut weight by two actual permutations in the half-window design.
    """
    if n<4 or n%2:raise ValueError('even n>=4 required')
    SS=set(S);g=[int((i+1)%n in SS)-int(i in SS) for i in range(n)]
    P=[i for i in range(n) if g[i]==1];N=[i for i in range(n) if g[i]==-1]
    if len(P)!=len(N) or len(P) not in (1,2):raise ValueError('cut needs 2 or 4 transitions')
    p=[None]*n;q=[None]*n
    def fill(u,a,b):
        # (e_u-e_{u-1})(e_a-e_b)^T
        p[u]=a;p[(u-1)%n]=b;q[u]=b;q[(u-1)%n]=a
    fill(0,P[0],N[0])
    if len(P)==2:fill(n//2,N[1],P[1])
    for i,j in zip([i for i in range(n) if p[i] is None],sorted(set(range(n))-set(p))):p[i]=q[i]=j
    assert p!=q and sorted(p)==sorted(q)==list(range(n));return tuple(p),tuple(q)
