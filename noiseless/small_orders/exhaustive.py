"""Integer bit-mask enumeration; independent of NumPy/HiGHS. Python stdlib only."""
from itertools import permutations, combinations, product
from pathlib import Path
import json, math, collections
D=Path(__file__).parent

def measure(p,r):
 a,b,c,d=r;return sum(c<=p[i]<d for i in range(a,b))
def queries(n):return [(*a,*b) for a,b in product(combinations(range(n),2),repeat=2)]
def corners(r):
 a,b,c,d=r;return [(a,c),(a,d),(b,c),(b,d)]
def cover_masks(n):
 ps=list(permutations(range(n)));pairs=list(combinations(ps,2));rs=queries(n)
 masks=[sum(1<<i for i,(p,q) in enumerate(pairs) if measure(p,r)!=measure(q,r)) for r in rs]
 return ps,pairs,rs,masks,(1<<len(pairs))-1

def full_check(n):
 ps,pairs,rs,masks,U=cover_masks(n);history=[];winner=None
 for k in range(1,len(rs)+1):
  tested=0;good=0
  for ix in combinations(range(len(rs)),k):
   tested+=1;cov=0
   for j in ix:cov|=masks[j]
   if cov==U:
    good+=1
    if winner is None:winner=[rs[j] for j in ix]
  history.append({'k':k,'families':tested,'separating_families':good})
  assert tested==math.comb(len(rs),k)
  if good:break
 assert winner is not None
 return {'n':n,'perms':len(ps),'pairs':len(pairs),'rectangles':len(rs),'exact_optimum':k,'history':history,'witness':winner}

def check_switch_obstruction(n):
 # For a family separating all transpositions, private-corner count alone
 # can rule it out as a universal separator. Construct a collision directly.
 ps,pairs,rs,masks,U=cover_masks(n);switch_U=sum(1<<j for j,(p,q) in enumerate(pairs) if sum(a!=b for a,b in zip(p,q))==2)
 if n!=4:raise ValueError(n)
 count=collections.Counter();example=None
 for ix in combinations(range(len(rs)),4):
  cnt=collections.Counter(c for j in ix for c in corners(rs[j]));cov=0
  for j in ix:cov|=masks[j]
  if cov&switch_U==switch_U:
   count['separate_all_single_swaps']+=1
   assert cov!=U
   i=next(i for i in range(len(pairs)) if not (cov>>i)&1);p,q=pairs[i];assert sum(a!=b for a,b in zip(p,q))>=3
   if example is None:example={'rectangles':[rs[j] for j in ix],'permutations':[p,q],'observations':[measure(p,rs[j]) for j in ix],'hamming_distance':sum(a!=b for a,b in zip(p,q))}
  if len(cnt)==n*n:
   count['cover_all_cyclic_adjacent_swap_cells']+=1
   assert cov!=U
 return {'n':n,'tested':math.comb(len(rs),4),'counts':dict(count),'example':example}

if __name__=='__main__':
 out={'exact':[full_check(n) for n in (2,3,4)],'swap_obstruction':check_switch_obstruction(4)}
 print(json.dumps(out,indent=2));(D/'EXHAUSTIVE.json').write_text(json.dumps(out,indent=2)+'\n')
