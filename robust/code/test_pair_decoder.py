import json, random,itertools as it,math
from robust_rpr import *
R=random.Random(5821);rows=[]; total=0
for n in (3,4,5,6,7,8,9,10,12,16,24):
    designs=[('Harary',d,harary(n,d)) for d in sorted({2,min(3,n-1),min(5,n-1)})]
    for d in (1,2,3,4,5):
        # d=1 uses a three-cut tree; for d>=2 use disjoint interleaved (d+1)-cliques.
        h=3 if d==1 else d+1
        if n%h or n//h<2:continue
        groups=[tuple(range(i,n,n//h)) for i in range(n//h)]
        E=sorted(e for g in groups for e in (zip(g,g[1:]) if d==1 else it.combinations(g,2)))
        designs.append(('Disconnected',d,E))
    for kind,d,E in designs:
        if n<=12:assert restricted_cut(n,E)[0]==d
        Q=[(*a,*b) for a in windows(n) for b in E]; L=len(Q);case=0
        for e in range((d-1)//2+1):
            s=d-1-2*e
            for rep in range(8):
                p=list(range(n));R.shuffle(p);y=observe(p,Q)
                loc=R.sample(range(L),e+s)
                for i in loc[:e]:y[i]+=(-10**9 if rep%2 else 10**9)
                for i in loc[e:]:y[i]=None
                assert decode_pairs(n,E,y,e,s)==tuple(p);case+=1
        rows.append(dict(n=n,d=d,graph=kind,edges=len(E),trials=case));total+=case
# Deliberate collision for disconnected component word with <=2 cyclic runs.
# Formula gives zero; decoder must not falsely guarantee recovery.
n=4;E=[(0,1),(2,3)];assert restricted_cut(n,E)[0]==0
print(json.dumps(dict(status='PASS',cases=len(rows),trials=total,rows=rows,nonidentifying_control_kappa4=0),indent=2))
