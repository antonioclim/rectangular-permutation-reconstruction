#!/usr/bin/env python3
'''Generate exact set-cover constraints for the n=5 universal identification problem.'''
from pathlib import Path
from itertools import permutations,combinations
import json,sys
n=5;R=[(*r,*c) for r in combinations(range(n),2) for c in combinations(range(n),2)]
P=list(permutations(range(n)))
def direct(p):return tuple(sum(c<=p[i]<d for i in range(a,b)) for a,b,c,d in R)
def prefix(p):
 f=[[sum(i<a and p[i]<b for i in range(n)) for b in range(n+1)] for a in range(n+1)]
 return tuple(f[b][d]-f[a][d]-f[b][c]+f[a][c] for a,b,c,d in R)
def separation(sigs):return sorted({sum((x!=y)<<i for i,(x,y) in enumerate(zip(a,b))) for a,b in combinations(sigs,2)},key=lambda x:(x.bit_count(),x))
def write(path,M):path.write_text(str(len(M))+'\n'+'\n'.join(' '.join(map(str,[x&((1<<64)-1),x>>64])) for x in M)+'\n')
def main(out):
 out.mkdir(exist_ok=True,parents=True);M=separation([direct(p) for p in P]);N=separation([prefix(p) for p in P]);assert M==N and len(M)==6040 and M[0]!=0
 minimal=[]
 for m in M:
  if not any(m&k==k for k in minimal):minimal.append(m)
 assert len(minimal)==5740
 write(out/'n5_constraints.txt',minimal);write(out/'n5_all_constraints.txt',N)
 # Independently check symmetry representatives for each informative rectangle under D5 x D5 and axis transpose.
 reps={0,1,11};orbits=set()
 for a,b,c,d in R:
  x=min((b-a)%5,(a-b)%5);y=min((d-c)%5,(c-d)%5);orbits.add(tuple(sorted((x,y))))
 assert orbits=={(1,1),(1,2),(2,2)} and {R[i] for i in reps}=={(0,1,0,1),(0,1,0,2),(0,2,0,2)}
 print(json.dumps({'status':'PASS','n':5,'rectangles':len(R),'permutations':len(P),'unordered_permutation_pairs':len(P)*(len(P)-1)//2,'distinct_constraints':len(M),'minimal_constraints':len(minimal),'symmetry_representatives':sorted(reps)},indent=2))
if __name__=='__main__':main(Path(sys.argv[1]))
