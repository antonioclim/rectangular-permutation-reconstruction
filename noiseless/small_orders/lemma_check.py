"""Finite adversarial witness checks for the private-corner argument."""
from itertools import combinations, permutations, product
from collections import Counter
from pathlib import Path
import json, math
from exhaustive import measure,queries,corners
D=Path(__file__).parent

def adjacent(a,b,n):
 return (a-b)%n in (1,n-1)
def orient(a,b,n):
 return (a,b) if (b-a)%n==1 else (b,a)
def single(n,rs,cs):
 p=[None]*n;q=[None]*n
 for i,j in zip(rs,cs):p[i]=j
 for i,j in zip(rs,reversed(cs)):q[i]=j
 fill=iter(sorted(set(range(n))-set(cs)))
 for i in range(n):
  if p[i] is None:p[i]=q[i]=next(fill)
 return tuple(p),tuple(q)
def private_witness(n,r,private):
 a,b,c,d=r;P=set(private)
 if adjacent(a,b,n):
  a,b=orient(a,b,n);z=next(z for z in (c,d) if {(a,z),(b,z)}<=P)
  p,q=single(n,((a-1)%n,b),((z-1)%n,z));return 'thin_row',p,q
 if adjacent(c,d,n):
  c,d=orient(c,d,n);z=next(z for z in (a,b) if {(z,c),(z,d)}<=P)
  p,q=single(n,((z-1)%n,z),((c-1)%n,d));return 'thin_col',p,q
 (x,y),(z,w)=next((u,v) for u,v in combinations(private,2) if u[0]!=v[0] and u[1]!=v[1])
 # Two disjoint swaps. Test both orientations of second swap and complete with identical assignments.
 ra=[(x-1)%n,x];rb=[(z-1)%n,z];ca=[(y-1)%n,y];cb=[(w-1)%n,w];assert len(set(ra+rb))==len(set(ca+cb))==4
 for C in (cb,cb[::-1]):
  p=[None]*n;q=[None]*n
  for R,A in [(ra,ca),(rb,C)]:
   for i,j in zip(R,A):p[i]=j
   for i,j in zip(R,reversed(A)):q[i]=j
  fill=iter(sorted(set(range(n))-set(ca+cb)))
  for i in range(n):
   if p[i] is None:p[i]=q[i]=next(fill)
  if measure(p,r)==measure(q,r):return 'thick_both',tuple(p),tuple(q)
 raise AssertionError('No opposite orientation')

def check():
 results=[]
 for n in range(3,8):
  rs=queries(n);R=[set(corners(r)) for r in rs];types=Counter();checks=0
  for j,r in enumerate(rs):
   for private in combinations(corners(r),3):
    cat,p,q=private_witness(n,r,private);assert p!=q and sorted(p)==sorted(q)==list(range(n));assert measure(p,r)==measure(q,r);types[cat]+=1;P=set(private)
    for i,s in enumerate(rs):
     if i==j or not P&R[i]:assert measure(p,s)==measure(q,s),(n,r,private,s,p,q);checks+=1
  results.append({'n':n,'rectangles':len(rs),'triples':sum(types.values()),'types':dict(types),'direct_collision_measurement_checks':checks})
 return results

def canonical(n,a,b):
 if a==0 and b==n:return None,False
 return ((0,a),True) if b==n else ((a,b),False)
def check_norm():
 checked=0
 for n in range(2,6):
  allr=list(combinations(range(n+1),2))
  for p in permutations(range(n)):
   for (a,b),(c,d) in product(allr,repeat=2):
    y=measure(p,(a,b,c,d));I,flip_i=canonical(n,a,b);J,flip_j=canonical(n,c,d)
    if I is None:assert y==d-c
    elif J is None:assert y==b-a
    else:
     v=measure(p,(*I,*J));ii=I[1]-I[0];jj=J[1]-J[0]
     if flip_i and flip_j:z=n-ii-jj+v
     elif flip_i:z=jj-v
     elif flip_j:z=ii-v
     else:z=v
     assert y==z
    checked+=1
 return checked

def check_upper():
 rows=[]
 for n in range(2,101):
  m=n//2;k=(n+1)//2;I=[(i,i+m) for i in range(k)];codes=[tuple(a<=r<b for a,b in I) for r in range(n)];assert len(set(codes))==n
  rows.append({'n':n,'intervals':k,'query_count':k*(n-1),'codes_distinct':True})
 # Directly check the resulting query design for every permutation up to n=8.
 nchecks=0
 for n in range(2,9):
  rects=[(a,b,j,j+1) for (a,b),j in product([(i,i+n//2) for i in range((n+1)//2)],range(n-1))]
  seen=set()
  for p in permutations(range(n)):
   key=tuple(measure(p,r) for r in rects);assert key not in seen;seen.add(key);nchecks+=1
  assert len(seen)==math.factorial(n)
 return {'code_sizes_checked':len(rows),'all_permutation_instances_checked':nchecks,'last_n':8}
if __name__=='__main__':
 out={'private_corner_witness_checks':check(),'interval_normalisation_measurements':check_norm(),'upper_bound_verification':check_upper()};(D/'LEMMA_CHECKS.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
