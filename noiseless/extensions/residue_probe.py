import sys,itertools as I,collections
sys.path.insert(0, str(__import__('pathlib').Path(__file__).resolve().parent));import rpr

def cases(n,J):
 B=[r for r in rpr.col_intervals(n) if r!=J];pair=[(i,j) for i in range(n) for j in range(n) if i!=j];zero=(0,0);sig=lambda u,rr:tuple(int(a<=u[0]<b)-int(a<=u[1]<b) for a,b in rr)
 table=collections.defaultdict(list)
 for u in pair:table[sig(u,B)].append(u)
 out=[]
 for u in pair+[zero]:
  key=tuple(-x for x in sig(u,B));vs=table[key][:]
  if not any(key):vs.append(zero)
  for v in vs:
   us=set(u) if u[0]!=u[1] else set();vs=set(v) if v[0]!=v[1] else set()
   if us&vs or (not us and not vs):continue
   if not vs:
    options=[(zero,zero)]+[(w,w[::-1]) for w in pair if not us&set(w)]
   else:
    c,d=v;options=[(v[::-1],zero),(zero,v[::-1])]
    for x in range(n):
     if x not in us|vs:options.extend([((d,x),(x,c)),((x,c),(d,x))])
   out.extend((u,v,w,z) for w,z in options)
 return out

def check(n,J,K,S,out):
 code=lambda i,rr:tuple(int(a<=i<b) for a,b in rr)
 C=[code(i,[J,K]) for i in range(n)];Z=[code(i,S) for i in range(n)]
 if len({c+z for c,z in zip(C,Z)})<n:return False
 dif=lambda u,cs:tuple(x-y for x,y in zip(cs[u[0]],cs[u[1]]))
 return all(not (Z[w[0]]==Z[w[1]] and dif(u,C)==dif(z,C)) for u,v,w,z in out)
for n in (9,15,21):
 s=n//3;J=(s,2*s);out=cases(n,J);print('n',n,'residual cases',len(out),flush=True)
 found=False;attempts=0
 # candidate missing cuts must be endpoints of J,K (to achieve full sep for S+J+K).
 for K in I.combinations(range(n),2):
  for gaps in I.combinations(sorted(set(J+K)),3):
   cuts=[i for i in range(n) if i not in gaps];L=len(cuts)//2;S=[(cuts[i],cuts[i+L]) for i in range(L)];attempts+=1
   if check(n,J,K,S,out):print('SUCCESS',n,J,K,gaps,S,flush=True);found=True;break
  if found:break
 print('attempts',attempts,'found',found,flush=True)
