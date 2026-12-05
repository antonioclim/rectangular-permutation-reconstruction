import itertools as I,collections,sys,numpy as np
sys.path.insert(0, str(__import__('pathlib').Path(__file__).resolve().parent));import rpr
for n in [8]:
 t=(n-2)//3;A=rpr.row_windows(n);C=rpr.col_intervals(n);P=np.array(list(I.permutations(range(n))),dtype=np.int16)
 print('n',n,'A',A,'C',C)
 for gaps in I.combinations(range(3*t),2):
  word=[]
  for i in range(3*t):
   word.append(i%t)
   if i in gaps:word.append(t)
  groups=[[i for i,x in enumerate(word) if x==j] for j in range(t+1)]
  Q=[]
  for g in groups:
   Q.extend((*a,*b) for a,b in I.product(A if len(g)==3 else C,zip(g,g[1:])))
  assert len(Q)==n*t+len(C)
  S=np.stack([((P[:,a:b]>=c)&(P[:,a:b]<d)).sum(axis=1) for a,b,c,d in Q],axis=1).astype(np.int8)
  m=len(np.unique(S,axis=0));print(gaps,word,m, 'PASS' if m==len(P) else '')
  if m==len(P):print('WITNESS',Q);break
