import sys,itertools as I,numpy as np,random,json,time
sys.path.insert(0, str(__import__('pathlib').Path(__file__).resolve().parent));import rpr
from pathlib import Path

def run(n,maxtries=1500):
 rng=random.Random(20261205+n);P=np.array(list(I.permutations(range(n))),dtype=np.int16);R=[(*r,*c) for r in I.combinations(range(n),2) for c in I.combinations(range(n),2)];X=np.stack([((P[:,a:b]>=c)&(P[:,a:b]<d)).sum(axis=1) for a,b,c,d in R],axis=1).astype(np.uint8)
 # A deterministic 64-bit hash used ONLY for grouping; final validation direct exact signatures.
 weight=rng.sample(range(1,2**62),len(R));w=np.array(weight,dtype=np.uint64);H=X.astype(np.uint64)*w;Q=rpr.canonical(n,rpr.best_design(n)[1]);idx=[R.index(r) for r in Q];start=len(idx);trace=[];attempts=0
 def collisions(keep):
  h=H[:,keep].sum(axis=1,dtype=np.uint64);s=np.argsort(h,kind='stable');a,b=s[:-1],s[1:];near=(h[a]==h[b]);pairs=[]
  if not np.any(near):return []
  pos=np.flatnonzero(near);groups=[];i=0
  while i<len(pos):
   j=i+1
   while j<len(pos) and pos[j]==pos[j-1]+1:j+=1
   a=s[pos[i]:pos[j-1]+2];groups.append(a);i=j
  for g in groups:
   for a,b in I.combinations(g,2):
    if np.array_equal(X[a,keep],X[b,keep]):pairs.append((a,b))
  return pairs
 def cover(pairs,available,k):
  if not pairs:return []
  A,B=np.array(pairs).T
  ds=X[A,:]!=X[B,:];ds=np.unique(ds,axis=0);avail=np.zeros(len(R),dtype=bool);avail[available]=True;ds&=avail
  # Pack constraints into bitsets of candidate ids. Exact search of at most k additions, but bounded per removal by pair count.
  masks=list({int.from_bytes(np.packbits(row,bitorder='little').tobytes(),'little') for row in ds});masks.sort(key=lambda m:(m.bit_count(),m));
  if not masks or masks[0]==0:return None
  def solve(M,k):
   if not M:return []
   if k==0:return None
   if k==1:
    x=M[0]
    for y in M[1:]:x&=y
    return [((x&-x).bit_length()-1)] if x else None
   # branch on smallest requirement; order high-coverage candidates.
   x=M[0];choices=[]
   while x:
    v=x&-x;x-=v;choices.append(v)
   choices.sort(key=lambda v:-sum(bool(m&v) for m in M))
   for v in choices:
    r=solve([m for m in M if not (m&v)],k-1)
    if r is not None:return [v.bit_length()-1]+r
   return None
  return solve(masks,k)
 for k in (2,3,4):
  allsubs=list(I.combinations(idx,k));rng.shuffle(allsubs)
  for rem in allsubs:
   if attempts>=maxtries:break
   attempts+=1;keep=[i for i in idx if i not in rem];pairs=collisions(keep)
   if len(pairs)>20000:continue
   res=cover(pairs,[i for i in range(len(R)) if i not in keep],k-1)
   if res is not None:
    new=sorted(set(keep+res));assert len(new)<len(idx);assert len(np.unique(X[:,new],axis=0))==len(P)
    trace.append({'removed':[R[i] for i in rem],'added':[R[i] for i in res],'new_count':len(new),'colliding_pairs_before_repair':len(pairs)});idx=new
    print('IMPROVED',n,len(idx),trace[-1],flush=True);break
  if len(idx)<start:break
 out={'n':n,'initial':start,'attempts':attempts,'final':len(idx),'witness':[R[i] for i in idx],'trace':trace,'direct_unique_signatures':len(np.unique(X[:,idx],axis=0)),'permutations':len(P),'scope':'bounded neighbourhood search; no infeasibility proof for other designs'}
 print(out,flush=True);return out
if __name__=='__main__':
 n=int(sys.argv[1]);out=run(n,int(sys.argv[2]));Path(sys.argv[3]).write_text(json.dumps(out,indent=2)+'\n')
