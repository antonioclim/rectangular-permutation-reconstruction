#!/usr/bin/env python3
'''Finite local witness audit for the M2 doubled-cell incidence obstruction.'''
import itertools as I,collections,json,sys,pathlib
from m2_math import complete,measure

def adj(a,b,n):return (a-b)%n in (1,n-1)
def forbidden(a,b,n):
 u,v=a;x,y=b
 if u==x:return adj(v,y,n)
 if v==y:return adj(u,x,n)
 return adj(u,x,n)==adj(v,y,n)
def corner_sign(rect,cell):
 a,b,c,d=rect;u,v=cell
 return (1 if u==a else -1)*(1 if v==c else -1) if u in (a,b) and v in (c,d) else 0
def cells(r):
 a,b,c,d=r;return set(I.product((a,b),(c,d)))
def witness(n,terms):
 d=collections.Counter()
 for (u,v),z in terms:
  for i,s in [(u,1),((u-1)%n,-1)]:
   for j,t in [(v,1),((v-1)%n,-1)]:d[i,j]+=z*s*t
 d={p:v for p,v in d.items() if v}
 if not d or any(abs(v)!=1 for v in d.values()):return None
 for axis in (0,1):
  for val in (-1,1):
   a=[p[axis] for p,v in d.items() if v==val]
   if len(a)!=len(set(a)):return None
 return complete(n,d)
def audit(n):
 R=[(*r,*c) for r in I.combinations(range(n),2) for c in I.combinations(range(n),2)];D=(0,0)
 states=[]
 for r in R:
  cs=cells(r)
  for a,b in I.combinations(sorted(cs),2):
   if D not in (cs-{a,b}) or forbidden(a,b,n):continue
   states.append((r,{a,b},cs-{a,b}))
 cnt=collections.Counter();example=None;hitsample=None;direct=0
 for i,(r,p,d) in enumerate(states):
  for t,q,e in states[i+1:]:
   if r==t or p&cells(t) or q&cells(r) or d==e:continue
   assert cells(r)&cells(t)=={D}
   pattern=[r,sorted(p),sorted(d),t,sorted(q),sorted(e)]
   rr=sorted({x for a in (r,t) for x in a[:2]});cc=sorted({x for a in (r,t) for x in a[2:]});spaced=all(not adj(x,y,n) for x,y in I.combinations(rr,2)) and all(not adj(x,y,n) for x,y in I.combinations(cc,2))
   hit=None
   for a in sorted(p):
    for b in sorted(q):
     terms=[(D,1),(a,-corner_sign(r,D)*corner_sign(r,a)),(b,-corner_sign(t,D)*corner_sign(t,b))];hit=witness(n,terms)
     if hit:break
    if hit:break
   cnt['patterns']+=1
   if spaced:cnt['pairwise_nonadjacent_patterns']+=1;assert hit is not None
   if hit is not None:
    cnt['three_switch_witness']+=1;assert measure(hit[0],[r,t])==measure(hit[1],[r,t]);direct+=2
    if hitsample is None:hitsample={'pattern':pattern,'terms':terms,'p':hit[0],'q':hit[1],'answers':measure(hit[0],[r,t])}
   else:
    cnt['not_excluded_by_this_test']+=1
    if example is None:example=pattern
 return {'n':n,'local_states':len(states),'counts':dict(cnt),'direct_rectangle_checks':direct,'sample_witness':hitsample,'sample_not_excluded':example}
if __name__=='__main__':
 a=[audit(n) for n in range(5,10)];pathlib.Path(sys.argv[1]).write_text(json.dumps(a,indent=2,sort_keys=True)+'\n');print(json.dumps({'status':'PASS','patterns':sum(x['counts']['patterns'] for x in a),'three_switch_witnesses':sum(x['counts']['three_switch_witness'] for x in a),'not_excluded':sum(x['counts']['not_excluded_by_this_test'] for x in a),'pairwise_nonadjacent_patterns':sum(x['counts'].get('pairwise_nonadjacent_patterns',0) for x in a),'direct_rectangle_checks':sum(x['direct_rectangle_checks'] for x in a)},indent=2))
