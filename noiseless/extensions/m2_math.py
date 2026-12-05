#!/usr/bin/env python3
'''Deterministic exact finite audits for M2 theorems; no network or optimiser.'''
import itertools as I, collections, json, pathlib, sys, hashlib, math

def intervals(n):return list(I.combinations(range(n),2))
def groups(n):
 s=n//3;return [list(range(i,3*s,s))+(list(range(3*s,n)) if i==0 else []) for i in range(s)]
def forest(gs):return [e for g in gs for e in zip(g,g[1:])]
def B(n):return forest(groups(n))
def surgery(n):
 assert n>=7 and n%2==1 and n%3 in (1,2)
 m=n//2;s=n//3;J=(s,2*s);K=(0,3*s-1)
 cuts=[i for i in range(n) if i not in (0,s,3*s-1)];L=len(cuts)//2
 S=list(zip(cuts[:L],cuts[L:]));bb=[x for x in B(n) if x!=J]
 Q=[(*a,*b) for a,b in I.product([(t,t+m) for t in range(m-1)],B(n))]
 Q += [(m-1,2*m-1,*b) for b in bb]+[(m-1,2*m,*b) for b in (J,K)]+[(2*m-1,2*m,*b) for b in S]
 assert len(Q)==m*(n-s)+m and len(Q)==len(set(Q));assert all(0<=a<b<n and 0<=c<d<n for a,b,c,d in Q)
 return Q,bb,J,K,S

def measure(p,Q):
 return tuple(sum(c<=p[i]<d for i in range(a,b)) for a,b,c,d in Q)
def exact_sig_count(n,Q):
 # A second representation, cumulative count table from the permutation itself.
 seen=set()
 for p in I.permutations(range(n)):
  pref=[[0]*(n+1)]
  for x in p:
   pref.append([v+int(x<j) for j,v in enumerate(pref[-1])])
  sig=tuple(pref[b][d]-pref[a][d]-pref[b][c]+pref[a][c] for a,b,c,d in Q)
  seen.add(sig)
 return len(seen)
def code(i,E):return tuple(int(a<=i<b) for a,b in E)
def vec(u,n):
 v=[0]*n
 if u is not None:v[u[0]]+=1;v[u[1]]-=1
 return tuple(v)
def res_audit(n):
 Q,bb,J,K,S=surgery(n);s=n//3
 pairs=list(I.permutations(range(n),2));Z=(0,)*len(bb);sig={};bins=collections.defaultdict(list)
 C=[code(i,bb) for i in range(n)];CS=[code(i,S) for i in range(n)];CK=[code(i,[J,K]) for i in range(n)]
 dif=lambda p,c:tuple(x-y for x,y in zip(c[p[0]],c[p[1]])) if p is not None else (0,)*len(c[0])
 for u in pairs:
  k=dif(u,C);assert k!=Z;sig[u]=k;bins[k].append(u)
 va=tuple((int(i in (n-1,s-1))-int(i in (0,s))) for i in range(n));vb=tuple((int(i in (2*s-1,3*s-1))-int(i in (2*s,n-1))) for i in range(n));expected={va,vb,tuple(-x for x in va),tuple(-x for x in vb)}
 pairs_uv=[];found=set()
 for u,k in sig.items():
  for v in bins.get(tuple(-x for x in k),[]):
   if set(u)&set(v):continue
   d=tuple(x+y for x,y in zip(vec(u,n),vec(v,n)));assert d in expected;found.add(d);pairs_uv.append((u,v))
 assert found==expected and len(pairs_uv)==16
 assert len(set(a+b for a,b in zip(CS,CK)))==n
 indist={tuple(sorted((i,j))) for i,j in I.combinations(range(n),2) if CS[i]==CS[j]};assert indist=={(0,n-1),(s-1,s),(3*s-2,3*s-1)}
 tests=0
 for u,v in pairs_uv:
  c,d=v;options=[(None,(d,c)),((d,c),None)]
  for x in range(n):
   if x not in set(u)|set(v):options.extend([((d,x),(x,c)),((x,c),(d,x))])
  for w,z in options:
   tests+=1
   # Test the actual interval sums, independently of the case table in the proof.
   assert not (not any(dif(w,CS)) and dif(u,CK)==dif(z,CK)),(n,u,v,w,z)
 return {'n':n,'queries':len(Q),'signed_pairs':len(pairs),'nonzero_disjoint_uv':len(pairs_uv),'residual_cases':tests,'missing_cut_pairs':[list(x) for x in sorted(indist)],'status':'PASS'}

def parts(n):
 def rec(x):
  if len(x)==n:yield tuple(x);return
  for a in range(max(x)+2):yield from rec(x+[a])
 yield from rec([0])
def cutmin(word):
 k=max(word)+1;n=len(word)
 if k==1:return n+100,None
 ans=min((sum(((mask>>word[i])&1)!=((mask>>word[(i+1)%n])&1) for i in range(n)),mask) for mask in range(1,1<<(k-1)))
 return ans

def part_edges(word):return forest([[i for i,j in enumerate(word) if j==c] for c in range(max(word)+1)])
def cut_vector(word,mask):return tuple(((mask>>word[(i+1)%len(word)])&1)-((mask>>word[i])&1) for i in range(len(word)))
def decomp4(v):
 a,b=[i for i,x in enumerate(v) if x==1];c,d=[i for i,x in enumerate(v) if x==-1]
 return (a,c),(d,b)
def switch_matrix(n,u,v,sign=1):return {(i,j):sign*x*y for i,x in ((u[0],1),(u[1],-1)) for j,y in ((v[0],1),(v[1],-1))}
def complete(n,D):
 d={p:v for p,v in D.items() if v};assert d and all(abs(v)==1 for v in d.values());a=[None]*n;b=[None]*n
 for (i,j),v in d.items():
  t=a if v==1 else b;assert t[i] is None;t[i]=j
 assert {i for i in range(n) if a[i] is None}=={i for i in range(n) if b[i] is None}
 assert len({x for x in a if x is not None})==sum(x is not None for x in a);assert len({x for x in b if x is not None})==sum(x is not None for x in b)
 unused=sorted(set(range(n))-{x for x in a if x is not None});assert unused==sorted(set(range(n))-{x for x in b if x is not None})
 for i,j in zip([i for i in range(n) if a[i] is None],unused):a[i]=b[i]=j
 return tuple(a),tuple(b)
def product_audit(n):
 pp=[(w,*cutmin(w),part_edges(w)) for w in parts(n)];ct=collections.Counter();best=None;failure=None
 for w,l,mask,A in pp:
  for z,k,mask2,F in pp:
   Q=[(*a,*b) for a,b in I.product(A,F)]
   if min(l,k)==2:
    if l==2:
     v=cut_vector(w,mask);u=(v.index(1),v.index(-1));t=(0,1)
    else:
     v=cut_vector(z,mask2);u=(0,1);t=(v.index(1),v.index(-1))
    p,q=complete(n,switch_matrix(n,u,t));assert measure(p,Q)==measure(q,Q);ct['excluded_cut2']+=1
   elif l==k==4:
    u1,u2=decomp4(cut_vector(w,mask));v1,v2=decomp4(cut_vector(z,mask2));D=switch_matrix(n,u1,v1);D.update(switch_matrix(n,u2,v2,-1));p,q=complete(n,D);assert measure(p,Q)==measure(q,Q);ct['excluded_two_cut4']+=1
   else:
    assert min(l,k)>=4 and max(l,k)>=6;ct['direct_candidates']+=1
    count=exact_sig_count(n,Q)
    if count==math.factorial(n):ct['injective']+=1;best=len(Q) if best is None else min(best,len(Q))
    else:
     ct['necessary_not_sufficient']+=1
     if failure is None:
      seen={}
      for p in I.permutations(range(n)):
       y=measure(p,Q)
       if y in seen:failure={'A':A,'B':F,'lambda_A':l if mask is not None else 'infinity','lambda_B':k if mask2 is not None else 'infinity','p':seen[y],'q':p,'answers':y};break
       seen[y]=p
 assert best==((n+1)//2)*(n-n//3)
 return {'n':n,'partitions_per_axis':len(pp),'partition_products':len(pp)**2,'counts':dict(ct),'minimum':best,'counterexample':failure}

def main(output):
 here=pathlib.Path(__file__).resolve().parent
 w=json.loads((here/'M0_N5_WITNESS.json').read_text());assert len(w)==10 and exact_sig_count(5,w)==120
 q7=surgery(7)[0];assert exact_sig_count(7,q7)==5040
 residuals=[res_audit(n) for n in range(7,126,2) if n%3 in (1,2)]
 pa=[product_audit(n) for n in range(3,7)]
 # Specific previously identified negative example, also independent from partition enumeration order.
 A=[(0,2),(1,4),(3,5)];F=[(0,2),(2,4),(1,3),(3,5)];Q=[(*a,*b) for a,b in I.product(A,F)];p=(0,1,5,3,4,2);q=(1,0,2,4,3,5);assert measure(p,Q)==measure(q,Q)
 out={'scope':'exact finite corroboration; arbitrary-order claims established by proof','n5_witness_signatures':120,'n7_surgery_queries':q7,'n7_surgery_signatures':5040,'surgery_residuals':residuals,'surgery_totals':{'orders':len(residuals),'signed_pairs':sum(x['signed_pairs'] for x in residuals),'nonzero_disjoint_uv':sum(x['nonzero_disjoint_uv'] for x in residuals),'residual_cases':sum(x['residual_cases'] for x in residuals)},'cartesian_partition_audit':pa,'cartesian_counterexample':{'A':A,'B':F,'p':p,'q':q,'answers':measure(p,Q)}}
 pathlib.Path(output).write_text(json.dumps(out,indent=2,sort_keys=True)+'\n');print(json.dumps({'status':'PASS','n5_witness_signatures':120,'n7_surgery_signatures':5040,'surgery_totals':out['surgery_totals'],'cartesian_products':sum(x['partition_products'] for x in pa),'cartesian_direct_candidates':sum(x['counts']['direct_candidates'] for x in pa),'cartesian_excluded_witnesses':sum(x['counts'].get('excluded_cut2',0)+x['counts'].get('excluded_two_cut4',0) for x in pa),'cartesian_minima':{x['n']:x['minimum'] for x in pa}},indent=2))
if __name__=='__main__':main(sys.argv[1])
