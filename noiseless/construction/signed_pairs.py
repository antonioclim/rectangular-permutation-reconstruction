"""Independent exhaustive check of the cut-graph/signed-pair equivalence for all interval families up to n=6."""
from itertools import combinations
from collections import Counter
from pathlib import Path
import json,sys

def audit(n):
    E=list(combinations(range(n),2));tot=1<<len(E);class_counts=Counter();min_edges=n;witness=None;by_cut=Counter();checked=0;product_witnesses=0;product_checks=0
    for mask in range(tot):
        edges=[e for i,e in enumerate(E) if mask>>i&1]
        # Direct signatures for all ordered signed pairs e_i-e_j, i != j.
        codes=[sum(1<<l for l,(a,b) in enumerate(edges) if a<=j<b) for j in range(n)]
        signs={(u&~v,v&~u) for i,u in enumerate(codes) for j,v in enumerate(codes) if i!=j};injective=len(signs)==n*(n-1)
        # Component quotient of the cyclic cuts, independently computed by flood fill.
        adj=[set() for i in range(n)]
        for a,b in edges:adj[a].add(b);adj[b].add(a)
        labels=[-1]*n;num=0
        for i in range(n):
            if labels[i]>=0:continue
            stack=[i];labels[i]=num
            while stack:
                x=stack.pop()
                for y in adj[x]:
                    if labels[y]<0:labels[y]=num;stack.append(y)
            num+=1
        # All bipartitions of the quotient, up to complement (first vertex on one side).
        cycle=[(labels[j],labels[(j+1)%n]) for j in range(n)]
        cut,bits=(None,None) if num==1 else min((sum(((bits>>a)&1)!=((bits>>b)&1) for a,b in cycle),bits) for bits in range(1,(1<<num)-1,2))
        expected=cut is None or cut>=6
        assert injective==expected,(n,edges,codes,labels,cut)
        # For the even half-shift row family, explicitly construct a complete
        # collision from the minimum cut for every noninjective column family.
        if n%2==0 and not injective:
            vals=[(bits>>lab)&1 for lab in labels];v=[vals[(j+1)%n]-vals[j] for j in range(n)];plus=[j for j,x in enumerate(v) if x==1];minus=[j for j,x in enumerate(v) if x==-1];assert len(plus)==len(minus) and len(plus) in (1,2)
            p=[None]*n;q=[None]*n
            def put(u,a,b):p[u]=a;p[(u-1)%n]=b;q[u]=b;q[(u-1)%n]=a
            put(0,plus[0],minus[0])
            if len(plus)==2:put(n//2,minus[1],plus[1])
            unused=set(range(n))-set(plus+minus)
            for i,j in zip([i for i in range(n) if p[i] is None],sorted(unused)):p[i]=q[i]=j
            assert sorted(p)==sorted(q)==list(range(n)) and p!=q
            for t in range(n//2):
                for a,b in edges:
                    assert sum(a<=p[i]<b for i in range(t,t+n//2))==sum(a<=q[i]<b for i in range(t,t+n//2)),(n,edges,p,q);product_checks+=1
            product_witnesses+=1
        checked+=1;class_counts['injective' if injective else 'noninjective']+=1;by_cut[str(cut)]+=1
        if injective and len(edges)<min_edges:min_edges=len(edges);witness=edges
    assert checked==tot and min_edges==n-n//3
    return {'n':n,'families':checked,'classification':dict(class_counts),'mincut_histogram':dict(by_cut),'exact_minimum_signed_pair_intervals':min_edges,'witness':witness,'even_product_collision_witnesses':product_witnesses,'even_product_direct_query_checks':product_checks}

if __name__=='__main__':
    data=[audit(n) for n in range(3,7)];Path(sys.argv[1]).write_text(json.dumps(data,indent=2,sort_keys=True)+'\n');print(json.dumps({'status':'PASS','all_interval_families':sum(x['families'] for x in data),'minima':[(x['n'],x['exact_minimum_signed_pair_intervals']) for x in data],'even_product_collision_witnesses':sum(x['even_product_collision_witnesses'] for x in data),'even_product_direct_query_checks':sum(x['even_product_direct_query_checks'] for x in data)},indent=2))
