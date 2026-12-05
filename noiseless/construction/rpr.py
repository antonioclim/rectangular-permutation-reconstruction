"""Exact RPR constructions. Linear half-open rectangles, fixed permutation margins."""
from itertools import product

def row_windows(n, short=False):
    m=n//2
    return [(t,t+m) for t in range(m if short else (n+1)//2)]

def col_groups(n):
    if n<3: raise ValueError('n>=3 required')
    s=n//3
    return [list(range(i,3*s,s))+(list(range(3*s,n)) if i==0 else []) for i in range(s)]

def col_intervals(n):
    return [(a,b) for g in col_groups(n) for a,b in zip(g,g[1:])]

def product_design(n):
    return [(*a,*b) for a,b in product(row_windows(n),col_intervals(n))]

def short_odd_design(n):
    if n<3 or n%2==0: raise ValueError('odd n>=3 required')
    return [(*a,*b) for a,b in product(row_windows(n,short=True),col_intervals(n))]+[(n-2,n-1,*b) for b in row_windows(n)]

def m0_design(n):
    if n==1:return []
    return [(*a,j,j+1) for a in row_windows(n) for j in range(n-1)]

def best_design(n):
    if n<1:raise ValueError(n)
    opts=[('M0',m0_design(n))]
    if n>=3:opts.append(('M1_PRODUCT',product_design(n)))
    if n>=3 and n%2:opts.append(('M1_SHORT_ODD',short_odd_design(n)))
    return min(opts,key=lambda x:len(x[1]))

def measure(p,Q):
    # Direct definition, independent of decoder.
    return tuple(sum(c<=p[i]<d for i in range(a,b)) for a,b,c,d in Q)

def canonical(n,Q):
    # Return the set of canonical, informative rectangle supports (known affine offsets omitted).
    out=set()
    for a,b,c,d in Q:
        if a==0 and b==n or c==0 and d==n:continue
        if b==n:a,b=0,a
        if d==n:c,d=0,c
        if a<b and c<d:out.add((a,b,c,d))
    return sorted(out)

def six_design(n):
    if n<6 or n%6:raise ValueError('positive multiple of six required')
    # Explicit prescribed order: for each row window, first-period then second-period column windows.
    s=n//3;m=n//2
    B=[(j,j+s) for j in range(2*s)]
    return [(*a,*b) for a,b in product([(t,t+m) for t in range(m)],B)]

def encode_fast_six(p):
    n=len(p)
    if n<6 or n%6 or sorted(p)!=list(range(n)):raise ValueError('not a valid permutation of order 6k')
    m=n//2;s=n//3
    counts=[0]*n
    for c in p[:m]:counts[c]+=1
    Y=[]
    for t in range(m):
        pref=[0]*(n+1)
        for j,c in enumerate(counts):pref[j+1]=pref[j]+c
        Y.extend(pref[j+s]-pref[j] for j in range(2*s))
        counts[p[t]]-=1;counts[p[t+m]]+=1
    return tuple(Y)

def decode_six(n,answers):
    """O(n^2) arithmetic operations; noiseless, promised valid data; validates result.
    Answers in six_design order. No factorial search or dictionary.
    """
    if n<6 or n%6:raise ValueError('positive multiple of six required')
    m=n//2;s=n//3
    if len(answers)!=2*s*m or any(type(x) is not int or not 0<=x<=s for x in answers):raise ValueError('invalid observations')
    Y=[list(answers[2*s*t:2*s*(t+1)]) for t in range(m)]
    Y.append([s-y for y in Y[0]])
    p=[None]*n
    for t in range(m):
        w=[b-a for a,b in zip(Y[t],Y[t+1])]
        w.extend([-w[i]-w[i+s] for i in range(s)])
        d=[w[(i+1)%n]-w[i] for i in range(n)]
        v=[0]*n
        for i in range(s):
            a,b,c=0,d[i],d[i]+d[i+s]
            med=sorted((a,b,c))[1]
            v[i],v[i+s],v[i+2*s]=a-med,b-med,c-med
        if v.count(-1)!=1 or v.count(1)!=1 or v.count(0)!=n-2:raise ValueError('incompatible signed row difference')
        p[t],p[t+m]=v.index(-1),v.index(1)
    if sorted(p)!=list(range(n)) or encode_fast_six(p)!=tuple(answers):raise ValueError('observations inconsistent with a permutation')
    return tuple(p)
