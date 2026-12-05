import json, random,itertools as it
from robust_rpr import *
r=random.Random(137);count=0;ws=0;prod=0
for n in range(3,13):
    All=list(it.combinations(range(n),2));Gs=[[],All]+[harary(n,d) for d in range(2,n)]+[sorted(r.sample(All,r.randint(0,len(All)))) for _ in range(12)]
    for G in Gs:
        for t in (1,2):
            a=restricted_cut(n,G,t);b=restricted_cut_polynomial(n,G,t);assert a==b
            count+=1
            if t==1 and n%2==0:
                p,q=cut_witness(n,b[1]);Q=[(*a,*B) for a in windows(n) for B in G]
                assert sum(a!=b for a,b in zip(observe(p,Q),observe(q,Q)))==b[0];ws+=1
# Connected-product extension: regular Harary graphs, exact witness from a switch.
for n in range(3,10):
    for a in range(2,n):
        if a*n%2:continue
        for b in range(2,n):
            if b*n%2:continue
            A=harary(n,a);B=harary(n,b);Q=[(*R,*C) for R in A for C in B];p=list(range(n));q=p.copy();q[0],q[-1]=q[-1],q[0]
            assert len(Q)==a*b*n*n//4 and sum(x!=y for x,y in zip(observe(p,Q),observe(q,Q)))==a*b
            prod+=1
print(json.dumps(dict(status='PASS',polynomial_cut_comparisons=count,realised_cut_witnesses=ws,connected_product_cases=prod),indent=2))
