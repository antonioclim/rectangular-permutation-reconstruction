"""Exact and deterministic tests. No solver required. All results are finite checks, not proofs of universal claims."""
from itertools import combinations, permutations, product
from collections import Counter
from pathlib import Path
from random import Random
import json, math, sys
import rpr
ROOT=Path(__file__).resolve().parent

def rank_mod(rows,p=101):
    # Full rank mod a prime certifies full rational column rank of integer rows.
    a=[[x%p for x in row] for row in rows]; n=len(a[0]);r=0
    for c in range(n):
        j=next((i for i in range(r,len(a)) if a[i][c]),None)
        if j is None:continue
        a[r],a[j]=a[j],a[r]; inv=pow(a[r][c],-1,p);a[r]=[(x*inv)%p for x in a[r]]
        for i in range(r+1,len(a)):
            if a[i][c]:
                b=a[i][c];a[i]=[(x-b*y)%p for x,y in zip(a[i],a[r])]
        r+=1
        if r==n:break
    return r

def sparse_audit():
    rows=[]
    for n in range(3,15):
        B=rpr.col_intervals(n);k=min(5,n);num=0
        for supp in combinations(range(n),k):
            A=[[1]*k]+[[int(a<=j<b) for j in supp] for a,b in B]
            assert rank_mod(A)==k,(n,supp);num+=1
        witness=None
        if n//3>=2:
            f=[int(j in rpr.col_groups(n)[0]) for j in range(n)]
            v=[f[(i+1)%n]-f[i] for i in range(n)]
            assert sum(v)==0 and sum(x!=0 for x in v)==6 and all(sum(v[a:b])==0 for a,b in B)
            witness=v
        rows.append(dict(n=n,support_size_tested=k,full_column_rank_checks=num,all_smaller_supports_covered=True,nonzero_six_support_witness=witness))
    return rows

def equality_degrees(n,Q):
    cnt=Counter((i,j) for a,b,c,d in Q for i,j in product((a,b),(c,d)))
    hist=Counter(cnt.values());priv=Counter(sum(cnt[i,j]==1 for i,j in product((a,b),(c,d))) for a,b,c,d in Q)
    return dict(cut_cells=len(cnt),multiplicity_histogram=dict(sorted(hist.items())),private_cells_per_rectangle=dict(sorted(priv.items())))

def direct_signatures():
    records=[]
    # The independent oracle uses row/column bit masks, NOT the encoder/decoder.
    # For every p and each distinct interval I, form the set of assigned columns via bit masks.
    for n in range(2,10):
        name,Q=rpr.best_design(n)
        if n==5:name='M0_MILP_WITNESS';Q=[tuple(q) for q in json.loads((ROOT/'M0_N5_WITNESS.json').read_text())]
        assert len(set(Q))==len(Q) and all(0<=a<b<n and 0<=c<d<n for a,b,c,d in Q)
        A=sorted(set((a,b) for a,b,c,d in Q));am={a:i for i,a in enumerate(A)}
        rows=[(am[a,b],(1<<d)-(1<<c)) for a,b,c,d in Q]
        seen=set();recovery=0
        for p in permutations(range(n)):
            masks=[sum(1<<p[i] for i in range(a,b)) for a,b in A];sig=bytes((masks[i]&mask).bit_count() for i,mask in rows)
            assert sig not in seen,(n,p);seen.add(sig)
            if n==6:
                ordered=rpr.measure(p,rpr.six_design(n));assert rpr.encode_fast_six(p)==ordered
                assert rpr.decode_six(n,ordered)==p;recovery+=1
        assert len(seen)==math.factorial(n);records.append(dict(n=n,design=name,rectangles=len(Q),distinct_signatures=len(seen),decoder_checks=recovery))
    return records

def private_pair_audit():
    # Generalisation of M0: private pair in same row/column with adjacent other cuts,
    # or diagonal with both adjacency flags identical, gives a collision.
    records=[]
    for n in range(3,8):
        rs=[(*a,*b) for a,b in product(combinations(range(n),2),repeat=2)]
        allcorn=[set(product((a,b),(c,d))) for a,b,c,d in rs];cases=Counter();measure_checks=0
        adjacent=lambda x,y:(x-y)%n in (1,n-1)
        def switch(u,v):
            z={};
            for i,j in product((0,1),repeat=2):z[((u-1+i)%n,(v-1+j)%n)]=1 if i==j else -1
            return z
        for r,corners in zip(rs,allcorn):
            for u,v in combinations(sorted(corners),2):
                a,b=u;c,d=v
                if a==c and adjacent(b,d):cat='same_row_adjacent_columns';sign=1
                elif b==d and adjacent(a,c):cat='same_col_adjacent_rows';sign=1
                elif a!=c and b!=d and adjacent(a,c)==adjacent(b,d):cat='diagonal_both_adjacent' if adjacent(a,c) else 'diagonal_neither_adjacent';sign=-1
                else:continue
                X=Counter(switch(*u));X.update({key:sign*val for key,val in switch(*v).items()});X={key:val for key,val in X.items() if val}
                p=[None]*n;q=[None]*n
                for (i,j),val in X.items():
                    assert val in (-1,1);a0=p if val==1 else q;assert a0[i] is None;a0[i]=j
                assert {i for i in range(n) if p[i] is None}=={i for i in range(n) if q[i] is None}
                unused=set(range(n))-set(x for x in p if x is not None);assert unused==set(range(n))-set(x for x in q if x is not None)
                for i,j in zip([i for i in range(n) if p[i] is None],sorted(unused)):p[i]=q[i]=j
                assert sorted(p)==sorted(q)==list(range(n)) and p!=q
                # Independent direct measurements, not merely the algebra of signed cut coefficients.
                for s,cells in zip(rs,allcorn):
                    if s==r or not ({u,v}&cells):assert rpr.measure(p,[s])==rpr.measure(q,[s]),(n,r,u,v,s,p,q);measure_checks+=1
                cases[cat]+=1
        records.append(dict(n=n,forbidden_pairs=dict(cases),total_pairs=sum(cases.values()),direct_collision_measurements=measure_checks))
    return records

def equality_counterexample():
    n=6;A=rpr.row_windows(n);B=[(0,1),(1,3),(2,4),(4,5)];Q=[(*a,*b) for a,b in product(A,B)];p=(0,1,2,4,5,3);q=(0,2,1,4,3,5)
    assert rpr.measure(p,Q)==rpr.measure(q,Q);deg=equality_degrees(n,Q);assert deg=={'cut_cells':36,'multiplicity_histogram':{1:24,2:12},'private_cells_per_rectangle':{2:12}}
    ps=list(permutations(range(n)));count=0
    for x in ps:
        y=rpr.measure(x,Q)
        for i,j in combinations(range(n),2):
            z=list(x);z[i],z[j]=z[j],z[i];assert y!=rpr.measure(z,Q);count+=1
    return dict(n=n,rectangles=Q,degree_conditions=deg,permutations=[p,q],equal_signature=rpr.measure(p,Q),directed_single_swap_checks=count)

def decoder_stress():
    rng=Random(20261205);records=[]
    for n in (12,18,24,60,120,300,600):
        cases=[tuple(range(n)),tuple(range(n-1,-1,-1)),tuple((i+n//2)%n for i in range(n))]
        for j in range(12):
            p=list(range(n));rng.shuffle(p);cases.append(tuple(p))
        direct_count=0
        for p in cases:
            obs=rpr.encode_fast_six(p)
            # Direct oracle for small cases and every structured identity instance up to n=120.
            if n<=60 or (n==120 and p==cases[0]):assert obs==rpr.measure(p,rpr.six_design(n));direct_count+=1
            assert rpr.decode_six(n,obs)==p
        # Adverse malformed inputs; never claim all error detection/correction.
        try:rpr.decode_six(n,[-1]*len(obs));raise AssertionError('malformed data accepted')
        except ValueError:pass
        records.append(dict(n=n,rectangles=n*n//3,decoded_cases=len(cases),direct_oracle_comparisons=direct_count))
    return records

def bounds_and_equality():
    rows=[];eq=[]
    for n in range(1,121):
        lb=0 if n==1 else 1 if n==2 else (n*n+2)//3
        name,Q=rpr.best_design(n);ub=len(Q)
        if n==5:ub=10;name='M0_MILP_WITNESS'
        assert lb<=ub
        if n>=3 and n%6==0:
            deg=equality_degrees(n,Q);assert deg['cut_cells']==n*n and deg['multiplicity_histogram']=={1:2*n*n//3,2:n*n//3} and deg['private_cells_per_rectangle']=={2:n*n//3};eq.append(dict(n=n,**deg))
        rows.append(dict(n=n,lower=lb,upper=ub,construction=name,exact_from_bounds=lb==ub,old_upper=(n-1)*((n+1)//2)))
    return rows,eq

if __name__=='__main__':
    out=Path(sys.argv[1]) if len(sys.argv)>1 else ROOT/'results'/'VALIDATION.json'
    b,eq=bounds_and_equality();data=dict(sparse_support_checks=sparse_audit(),private_pair_checks=private_pair_audit(),exhaustive_injectivity=direct_signatures(),equality_counterexample=equality_counterexample(),decoder_stress=decoder_stress(),bounds=b,equality_incidence_checks=eq)
    out.write_text(json.dumps(data,indent=2,sort_keys=True)+'\n');print(json.dumps({'status':'PASS','sparse_rank_checks':sum(x['full_column_rank_checks'] for x in data['sparse_support_checks']),'forbidden_private_pairs_checked':sum(x['total_pairs'] for x in data['private_pair_checks']),'private_pair_direct_measurements':sum(x['direct_collision_measurements'] for x in data['private_pair_checks']),'all_permutation_instances':sum(x['distinct_signatures'] for x in data['exhaustive_injectivity']),'decoder_exhaustive':720,'decoder_stress_cases':sum(x['decoded_cases'] for x in data['decoder_stress']),'equality_orders_checked':len(eq),'negative_control_single_swap_checks':data['equality_counterexample']['directed_single_swap_checks']},indent=2))
