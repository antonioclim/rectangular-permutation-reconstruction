#!/usr/bin/env python3
"""Direct integer verification of the finite certificate and negative controls."""
from pathlib import Path
from itertools import permutations, combinations, product
from collections import Counter
from fractions import Fraction
import argparse, json, math

def count(p,R):
 a,b,c,d=R;return sum(int(c<=p[i]<d) for i in range(a,b))
def sig(p,qs):return tuple(count(p,r) for r in qs)
def rects(n):return [(*a,*b) for a,b in product(combinations(range(n),2),repeat=2)]
def masks(path):
 lines=path.read_text().splitlines();k=int(lines[0]);assert k==len(lines)-1
 out=[lo+(hi<<64) for lo,hi in (map(int,line.split()) for line in lines[1:])];assert all(0<x<1<<100 for x in out) and len(set(out))==k
 return out

def direct_mask_audit(m2):
 n=5;P=list(permutations(range(n)));Q=rects(n);assert len(Q)==100;S=[sig(p,Q) for p in P];M=set()
 # Build masks with OR, independently of the archived prefix/count code.
 for a,b in combinations(S,2):
  z=0
  for i,(u,v) in enumerate(zip(a,b)):
   if u!=v:z|=1<<i
  assert z;M.add(z)
 full=masks(m2/'results/n5_all_constraints.txt');minimal=masks(m2/'results/n5_constraints.txt');assert M==set(full) and len(M)==6040 and len(minimal)==5740;assert set(minimal)<=M
 # Each discarded mask contains a retained mask; no retained mask contains another.
 assert all(any(a&b==b for b in minimal) for a in M-set(minimal));assert not any(a&b==b or a&b==a for a,b in combinations(minimal,2))
 # For each of the 200 row/column D5 actions including transposition, obtain the
 # induced permutation of query indices by comparing binary incidence vectors
 # up to axis complements. Check permutation signatures for ALL 120 inputs.
 # No use of the archived symmetry calculation.
 def canonical_subset(s):
  s=set(s);t=set(range(n))-s
  # Exactly one of an informative interval and its complement avoids final position.
  if n-1 in s:s=t
  assert s and s==set(range(min(s),max(s)+1));return min(s),max(s)+1
 qidx={r:i for i,r in enumerate(Q)};reps={0,1,11};orbits={i:set() for i in reps};checks=0
 for row_sign,row_shift,col_sign,col_shift,trans in product((-1,1),range(n),(-1,1),range(n),(False,True)):
  row=[(row_sign*i+row_shift)%n for i in range(n)];col=[(col_sign*i+col_shift)%n for i in range(n)];mp=[];normal=[]
  for a,b,c,d in Q:
   I={row[i] for i in range(a,b)};J={col[j] for j in range(c,d)}
   if trans:I,J=J,I
   flipI=n-1 in I;flipJ=n-1 in J;lenI,lenJ=len(I),len(J)
   ridx=qidx[(*canonical_subset(I),*canonical_subset(J))];mp.append(ridx);normal.append((flipI,flipJ,lenI,lenJ))
  assert len(set(mp))==100
  for i,j in enumerate(mp):
   if j in reps:orbits[j].add(i)
  for p,y in zip(P,S):
   pp=[None]*n
   for i,j in enumerate(p):
    if trans:pp[col[j]]=row[i]
    else:pp[row[i]]=col[j]
   yy=sig(pp,Q)
   for i,j in enumerate(mp):
    a,b,u,v=normal[i];z=y[i]
    if a:z=v-z
    if b:z=(n-u if a else u)-z
    assert yy[j]==z,(i,j,p,row,col,trans);checks+=1
 assert set.union(*orbits.values())==set(range(100)) and sum(map(len,orbits.values()))==100
 w=json.loads((m2/'M0_N5_WITNESS.json').read_text());assert len(w)==len(set(map(tuple,w)))==10;assert len({sig(p,w) for p in P})==120
 return {'n':5,'pair_constraints':7140,'distinct_masks':len(M),'minimal_masks':len(minimal),'discarded_masks':len(M)-len(minimal),'symmetry_actions':200,'symmetry_response_checks':checks,'symmetry_orbit_sizes':{str(k):len(v) for k,v in sorted(orbits.items())},'upper_witness_signatures':120}

def negative_audit(m2,m1,m0):
 # Check all three specific cancellation examples using the direct definition.
 cases=[('M0-four',[(a,b,c,d) for (a,b),(c,d) in product([(0,2),(1,3)],repeat=2)],(0,1,3,2),(1,0,2,3),(2,1,1,1),True),('M1-equality',[(*a,*b) for a,b in product([(0,3),(1,4),(2,5)],[(0,1),(1,3),(2,4),(4,5)])],(0,1,2,4,5,3),(0,2,1,4,3,5),(1,2,1,0,0,2,1,1,0,1,1,1),True),('M2-cut4-cut6',[(*a,*b) for a,b in product([(0,2),(1,4),(3,5)],[(0,2),(2,4),(1,3),(3,5)])],(0,1,5,3,4,2),(1,0,2,4,3,5),(2,0,1,0,1,1,1,1,0,1,0,2),False)]
 result=[]
 for name,Q,p,q,y,check_swaps in cases:
  n=len(p);assert sorted(p)==sorted(q)==list(range(n)) and p!=q;assert sig(p,Q)==sig(q,Q)==y;tested=0
  if check_swaps:
   for a in permutations(range(n)):
    x=sig(a,Q)
    for i,j in combinations(range(n),2):
     b=list(a);b[i],b[j]=b[j],b[i];assert sig(b,Q)!=x;tested+=1
  result.append({'id':name,'queries':len(Q),'collision_answers':y,'transposition_checks':tested})
 # Verify the exact doubly stochastic counterexample and invisibility on the main design.
 n=6;v=[1,-1,1,-1,1,-1];d=[[int(i==0)*v[j]-int(i==1)*v[j] for j in range(n)] for i in range(n)];X=[[[Fraction(1,6)+s*Fraction(d[i][j],12) for j in range(n)] for i in range(n)] for s in (-1,1)]
 for a in X:
  assert all(x>=0 for r in a for x in r) and all(sum(r)==1 for r in a) and all(sum(a[i][j] for i in range(n))==1 for j in range(n))
 assert X[0]!=X[1]
 for t,j in product(range(3),range(4)):assert sum(X[0][i][l] for i in range(t,t+3) for l in range(j,j+2))==sum(X[1][i][l] for i in range(t,t+3) for l in range(j,j+2))
 # Check q3 proof's weight premise directly for all canonical queries and all binary patterns.
 Q3=rects(3)
 for R in Q3:
  a,b,c,d=R;data=[]
  for p in permutations(range(3)):
   z=count(p,R);I=b-a;J=d-c
   if I==2:z=J-z;I=1
   if J==2:z=I-z
   data.append(z)
  assert sorted(data)==[0,0,0,0,1,1]
 min_weight=sum(sorted(sum(x) for x in product((0,1),repeat=3))[:6]);assert min_weight==7
 # Correct the concatenated attempt counts from M2's raw log.
 import re
 log=(m2/'results/RESIDUE_0_PROBE.log').read_text();attempts=list(map(int,re.findall(r'attempts (\d+) found False',log)));assert attempts==[98,338,722]
 # Confirm exact formula for all retained finite bounds, including special cases.
 table=json.loads((m2/'results/BOUNDS_M2.json').read_text());special={1:0,2:1,3:4,4:6,5:10,6:12}
 for row in table:
  n=row['n'];m=n//2;b=n-n//3;c=(n+1)//2*b if n>=3 else special[n];lo=special[n] if n in special else (n*n+2)//3
  up=special[n] if n in special else min(c,(n-1)*((n+1)//2),m*b+m+1 if n%2 else c,m*b+m if n%6 in (1,5) else c)
  assert row['lower']==lo and row['upper']==up and row['cartesian_optimum']==c and row['gap']==up-lo,(row,lo,up,c)
 return {'collision_examples':result,'doubly_stochastic_exact_rational_query_checks':12,'q3_minimum_total_weight_six_distinct_3bit_strings':min_weight,'q3_total_weight_if_three_queries':6,'odd_residue_failed_attempts':attempts,'odd_residue_failed_total':sum(attempts),'bound_rows_recomputed':len(table)}

if __name__ == '__main__':
 if not __debug__: raise SystemExit('Run without -O.')
 p=argparse.ArgumentParser(description=__doc__); p.add_argument('--root',type=Path,default=Path(__file__).resolve().parents[2]); a=p.parse_args(); r=a.root
 report={'finite_certificate':direct_mask_audit(r/'extensions'),'negative_controls_and_formulas':negative_audit(r/'extensions',r/'construction',r/'small_orders'),'scope':'Direct finite computations; not formal proof or independent human review.'}
 print(json.dumps(report,indent=2,sort_keys=True))
