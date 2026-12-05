"""Deterministic finite corroboration of robust and structural results. Requires NumPy.
Uses direct response evaluation and independent cut enumeration.
"""
import itertools as it, json, random, math, sys, time
from collections import Counter
from pathlib import Path
import numpy as np
from robust_rpr import *
R=random.Random(20261205)

def all_edges(n): return list(it.combinations(range(n),2))
def cut_oracle(n,E,limit=None):
    ans=[]
    for bits in range(1,1<<(n-1)):
        b=[0]+[(bits>>i)&1 for i in range(n-1)]
        if limit is None or sum(b[i]!=b[i-1] for i in range(n))<=limit:
            ans.append(sum(b[i]!=b[j] for i,j in E))
    return min(ans)
def graph_masks(n,random_count=32):
    E=all_edges(n); L=len(E)
    if n<=4: return list(range(1<<L))
    special=[0,(1<<L)-1]
    for d in range(2,n): special.append(sum(1<<E.index(e) for e in harary(n,d)))
    return sorted(set(special+[R.randrange(1<<L) for _ in range(random_count)]))
def direct_weight_matrix(n):
    E=all_edges(n); A=windows(n)
    S=np.asarray([observe(p,[(*a,*b) for a in A for b in E]) for p in it.permutations(range(n))],dtype=np.int16).reshape((-1,len(A),len(E)))
    return np.concatenate([(S[i+1:]!=S[i]).sum(axis=1,dtype=np.uint8) for i in range(len(S)-1)])
def subset_min(W,E,masks):
    # Chunk to limit RAM. Dot products fit in uint16 for this small test.
    select=np.asarray([[(mask>>i)&1 for i in range(len(E))] for mask in masks],dtype=np.uint16).T
    out=np.full(len(masks),65535,dtype=np.uint16)
    for i in range(0,len(W),10000): out=np.minimum(out,(W[i:i+10000].astype(np.uint16)@select).min(axis=0))
    return out.tolist()
res={}
# Harary checks independently enumerate all cuts at orders 3..12.
rows=[]
for n in range(3,13):
    for d in range(2,n):
        E=harary(n,d); Q=design(n,d)
        lam=cut_oracle(n,E)
        assert lam==d and len(E)==(n*d+1)//2
        cov=Counter((u,v) for a,b,c,z in Q for u in (a,b) for v in (c,z))
        assert len(cov)==n*n and min(cov.values())==d and len(Q)==len(set(Q))
        p,q=min_distance_witness(n,d); dm=sum(a!=b for a,b in zip(observe(p,Q),observe(q,Q)))
        assert dm==d
        rows.append(dict(n=n,d=d,queries=len(Q),mincut=lam,min_corner=min(cov.values()),witness_distance=dm))
res['harary_cases']=rows
# Exact restricted-cut characterization of all even half-window products.
rows=[]
for n in (4,6):
    E=all_edges(n); masks=graph_masks(n,48); W=direct_weight_matrix(n); actual=subset_min(W,E,masks)
    for mask,a in zip(masks,actual):
        G=[e for i,e in enumerate(E) if mask>>i&1]
        expected=cut_oracle(n,G,4)
        assert a==expected,(n,mask,a,expected)
        rows.append(dict(n=n,graph_mask=mask,edges=len(G),min_distance=a,pairs=len(W)))
res['restricted_cut_cases']=rows
# R3 sparse balanced ternary vectors, direct all unordered pairs.
rows=[]
for n in range(3,9):
    E=all_edges(n); masks=graph_masks(n,12)
    for t in range(1,min(3,n//2)+1):
        V=[]
        for h in range(min(t,n//2)+1):
            for P in it.combinations(range(n),h):
                for N in it.combinations([i for i in range(n) if i not in P],h):
                    v=[0]*n
                    for i in P:v[i]=1
                    for i in N:v[i]=-1
                    V.append(v)
        F=np.cumsum(np.pad(np.array(V,dtype=np.int16),((0,0),(1,0))),axis=1)
        S=np.stack([F[:,b]-F[:,a] for a,b in E],axis=1)
        W=np.concatenate([(S[i+1:]!=S[i]).astype(np.uint8) for i in range(len(S)-1)])
        for mask,a in zip(masks,subset_min(W,E,masks)):
            G=[e for i,e in enumerate(E) if mask>>i&1]
            expected=cut_oracle(n,G,4*t)
            assert a==expected,(n,t,mask,a,expected)
            rows.append(dict(n=n,t=t,graph_mask=mask,signals=len(V),pairs=len(W),distance=a))
res['sparse_cut_cases']=rows
# Error/erasure decoder. Exhaustive positions for n=3,4 (all permutations),
# with one chosen adversarial integer per substitution, not all magnitudes.
counts=Counter(); boundary=[]
def trial(p,d,e,s,errors,erasures,delta):
    Q=design(len(p),d); y=observe(p,Q)
    for i in errors: y[i]+=delta
    for i in erasures:y[i]=None
    assert decode(len(p),d,y,e,s)==tuple(p)
for n in (3,4):
    for d in range(2,n):
        L=len(design(n,d))
        for e in range((d-1)//2+1):
            s=d-1-2*e
            for p in it.permutations(range(n)):
                for er in it.combinations(range(L),e):
                    for es in it.combinations([i for i in range(L) if i not in er],s):
                        trial(p,d,e,s,er,es,(-97 if (sum(er)+sum(es))%2 else 103));counts['exhaustive_position_patterns']+=1
# Deterministic stress, errors and erasures concentrated in same row window or spread.
for n in (5,6,7,9,12,16,24,40):
    for d in sorted({2,min(3,n-1),min(5,n-1),min(9,n-1)}):
        L=len(design(n,d)); block=len(harary(n,d))
        for e in range((d-1)//2+1):
            for rep in range(5):
                p=list(range(n));R.shuffle(p); s=R.randrange(d-2*e)
                domain=range(block) if rep%2 else range(L); loc=R.sample(domain,e+s)
                trial(p,d,e,s,loc[:e],loc[e:],(-10**12 if rep%2 else 10**12+1));counts['stress_patterns']+=1
# Sharp impossibility at 2e+s=d: construct common word of two codewords.
for n in (3,4,5,6,9,12):
    for d in sorted({2,min(3,n-1),min(5,n-1),n-1}):
        p,q=min_distance_witness(n,d);Q=design(n,d); x=observe(p,Q); z=observe(q,Q)
        diff=[i for i,(a,b) in enumerate(zip(x,z)) if a!=b]; assert len(diff)==d
        e=d//2;s=d-2*e;y=x.copy()
        for i in diff[:s]:y[i]=None
        for i in diff[s:s+e]:y[i]=z[i]
        assert sum(a is not None and a!=b for a,b in zip(y,x))==e
        assert sum(a is not None and a!=b for a,b in zip(y,z))==e
        boundary.append(dict(n=n,d=d,e=e,s=s,p=p,q=q,differing_coordinates=diff))
# Rejection contract and deliberately ambiguous out-of-radius word (no guarantee).
try: decode(4,3,[None]*12,1,1); raise AssertionError('budget accepted')
except ValueError: counts['invalid_budget_rejected']+=1
try: decode(4,3,[None]*12,0,2); raise AssertionError('too many erasures accepted')
except DecodeError: counts['too_many_erasures_rejected']+=1
res['decoder']=dict(counts);res['boundary_ambiguity']=boundary
# R2: all 3^6 fixed-partition spanning-tree variants at n=6.
# Direct signatures; use precomputed window/column responses.
n=6;A=windows(n); groups=[(0,2,4),(1,3,5)]
opts=[list(it.combinations(list(it.combinations(g,2)),2)) for g in groups]
E=all_edges(n);P=list(it.permutations(range(n)))
S=np.asarray([observe(p,[(*a,*b) for a in A for b in E]) for p in P],dtype=np.uint8)
cart=0;seen=set()
for choices in it.product(range(3),repeat=6):
    B=[tuple(sorted(opts[0][choices[2*i]]+opts[1][choices[2*i+1]])) for i in range(3)]
    Q=tuple((*a,*b) for a,BB in zip(A,B) for b in BB);seen.add(Q)
    indices=[i*len(E)+E.index(b) for i,BB in enumerate(B) for b in BB]
    assert len({bytes(v) for v in S[:,indices]})==math.factorial(n)
    cart+=len(set(B))==1
assert len(seen)==729 and cart==9
res['R2_n6']=dict(families=len(seen),cartesian=cart,noncartesian=len(seen)-cart,permutations_per_family=720,signature_checks=len(seen)*720)
res['status']='PASS';print(json.dumps(res,indent=2))
