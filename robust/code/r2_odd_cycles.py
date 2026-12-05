"""Explicit n=9 equality layout of 3-cycles: a negative control.
All known local necessary conditions checked; direct enumeration tests injectivity.
"""
import itertools as it,json
from collections import Counter,defaultdict
import numpy as np
from robust_rpr import observe
n=9; rows=[(0,1,6),(2,3,7),(4,5,8)]; cols=[(0,2,1),(3,5,4),(6,8,7)]
Q=[];blocks=[]
for A in rows:
    for B in cols:
        start=len(Q)
        for k in range(3): Q.append((*sorted(a for i,a in enumerate(A) if i!=k),*sorted(b for i,b in enumerate(B) if i!=k)))
        blocks.append(list(range(start,start+3)))
assert len(Q)==len(set(Q))==27
cells=[set(it.product((a,b),(c,d))) for a,b,c,d in Q];cov=Counter(z for c in cells for z in c)
assert len(cov)==81 and set(cov.values())=={1,2}
assert Counter(cov.values())=={1:54,2:27}
adj=lambda a,b:(a-b)%n in (1,n-1)
for C in cells:
    priv=[z for z in C if cov[z]==1];assert len(priv)==2
    (a,c),(b,d)=priv
    assert a!=b and c!=d and adj(a,b)!=adj(c,d) # diagonal pair with one axis adjacent
pairs=[]
for i,j in it.combinations(range(len(Q)),2):
    z=cells[i]&cells[j]
    if len(z)==1:
        a=set(x for x,y in cells[i]|cells[j]);b=set(y for x,y in cells[i]|cells[j])
        assert len(a)==len(b)==3
        assert any(adj(x,y) for x,y in it.combinations(a,2)) or any(adj(x,y) for x,y in it.combinations(b,2))
        pairs.append((i,j))
assert len(pairs)==27 and set(pairs)=={p for block in blocks for p in it.combinations(block,2)}
P=np.array(list(it.permutations(range(n))),dtype=np.uint8)
S=np.stack([((P[:,a:b]>=c)&(P[:,a:b]<d)).sum(axis=1,dtype=np.uint8) for a,b,c,d in Q],axis=1)
words=np.ascontiguousarray(S).view(np.dtype((np.void,len(Q)))).ravel()
uniq,ix,cnt=np.unique(words,return_index=True,return_counts=True)
res=dict(n=n,queries=Q,private_cells=54,doubled_cells=27,rectangle_cycles=[3]*9,three_switch_test='PASS',private_pair_test='PASS',permutations=len(P),distinct_signatures=len(uniq),max_fibre=int(cnt.max()),identifying=bool(len(uniq)==len(P)))
if len(uniq)<len(P):
    w=uniq[np.flatnonzero(cnt>1)[0]]; i,j=np.flatnonzero(words==w)[:2];p=P[i].tolist();q=P[j].tolist()
    assert p!=q and observe(p,Q)==observe(q,Q)
    res.update(collision=dict(p=p,q=q,signature=observe(p,Q)))
print(json.dumps(res,indent=2))
