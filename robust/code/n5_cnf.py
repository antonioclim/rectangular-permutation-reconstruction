"""Independent exact Boolean formulation, direct rectangle observations.
Produces DIMACS for all pairs with a sequential unary counter and three
symmetry-root cases. Optional libz3 check with a bounded timeout.
No reliance on archived search masks or C++ branching/pruning.
"""
import itertools as it,json,ctypes as ct,ctypes.util,sys,time
from pathlib import Path

def instance(n=5,budget=9):
    E=list(it.combinations(range(n),2)); Q=[(*a,*b) for a in E for b in E]
    P=list(it.permutations(range(n)))
    A=[[sum(c<=p[i]<d for i in range(a,b)) for a,b,c,d in Q] for p in P]
    masks=sorted({tuple(i+1 for i,(a,b) in enumerate(zip(u,v)) if a!=b) for u,v in it.combinations(A,2)})
    assert len(masks)==6040 and len(Q)==100 and all(masks)
    clauses=list(masks);nv=len(Q)
    # Sequential counter: s(i,j) implies at least j inputs among first i
    # may be true; forward implications force s(i,j) whenever >=j actually true.
    # Forbid any prefix at budget+1. Reverse directions unnecessary for <=k.
    idx={}
    for i in range(1,len(Q)+1):
        for j in range(1,min(i,budget+1)+1):nv+=1;idx[i,j]=nv
    for i in range(1,len(Q)+1):
        clauses.append((-i,idx[i,1]))
        for j in range(1,min(i-1,budget+1)+1):
            clauses.append((-idx[i-1,j],idx[i,j]))
            if j<budget+1: clauses.append((-i,-idx[i-1,j],idx[i,j+1]))
    for i in range(budget+1,len(Q)+1):clauses.append((-idx[i,budget+1],))
    # Every identifying design has a nonempty family; dihedral rotations,
    # reflections and axis transpose put any one rectangle in a root orbit.
    roots=[Q.index(q)+1 for q in [(0,1,0,1),(0,1,0,2),(0,2,0,2)]]
    witness=[Q.index(q)+1 for q in [(0,1,0,3),(0,2,1,2),(0,3,1,4),(1,2,1,4),(1,3,0,2),(1,3,1,4),(1,4,0,3),(1,4,2,4),(2,4,0,3),(3,4,1,3)]]
    assert all(set(witness).intersection(c) for c in masks)
    return nv,clauses,roots,witness,len(masks)

def check_z3(nv,clauses,timeout_ms):
    z=ct.CDLL(ctypes.util.find_library('z3'))
    def bind(name,ret,*args):
        f=getattr(z,name);f.restype=ret;f.argtypes=args;return f
    P=ct.c_void_p; S=ct.c_char_p
    mk=bind('Z3_mk_config',P); setting=bind('Z3_set_param_value',None,P,S,S); ctxmk=bind('Z3_mk_context',P,P)
    dele=bind('Z3_del_config',None,P); end=bind('Z3_del_context',None,P)
    ev=bind('Z3_eval_smtlib2_string',S,P,S)
    cfg=mk();setting(cfg,b'timeout',str(timeout_ms).encode());ctx=ctxmk(cfg);dele(cfg)
    lit=lambda i:f'x{i}' if i>0 else f'(not x{-i})'
    text='(set-option :timeout '+str(timeout_ms)+')\n'+''.join(f'(declare-const x{i} Bool)\n' for i in range(1,nv+1))+''.join('(assert '+(lit(c[0]) if len(c)==1 else '(or '+' '.join(map(lit,c))+')')+')\n' for c in clauses)+'(check-sat-using sat)\n(get-info :reason-unknown)\n'
    start=time.monotonic(); ans=ev(ctx,text.encode()).decode(errors='replace');elapsed=time.monotonic()-start;end(ctx)
    return dict(answer=ans,elapsed=elapsed,timeout_ms=timeout_ms)

def main():
    import subprocess
    out=Path(sys.argv[1]);out.mkdir(exist_ok=True,parents=True)
    nv,C,roots,witness,mask_count=instance(); receipts=[]
    for root in roots:
        clauses=C+[(root,)]
        dimacs=out/f'root_{root-1}.cnf'
        dimacs.write_text(f'p cnf {nv} {len(clauses)}\n'+''.join(' '.join(map(str,c))+' 0\n' for c in clauses),encoding='ascii')
        start=time.monotonic()
        try:
            r=subprocess.run([sys.executable,'-B',__file__,'--solve',str(dimacs)],capture_output=True,text=True,timeout=8)
            result=dict(returncode=r.returncode,stdout=r.stdout,stderr=r.stderr)
        except subprocess.TimeoutExpired as exc:
            result=dict(status='OS_TIMEOUT',stdout=(exc.stdout or b'').decode() if isinstance(exc.stdout,bytes) else exc.stdout,stderr=(exc.stderr or b'').decode() if isinstance(exc.stderr,bytes) else exc.stderr)
        result.update(root_zero_based=root-1,variables=nv,clauses=len(clauses),elapsed=time.monotonic()-start)
        receipts.append(result)
        print(json.dumps(result),file=sys.stderr,flush=True)
    print(json.dumps(dict(status='BOUNDED_ATTEMPT_NO_PROOF_CHECKER',masks=mask_count,positive_query_variables=100,roots=receipts,witness_1_based=witness,proof_certificate=False),indent=2))
if __name__=='__main__':
    if len(sys.argv)>1 and sys.argv[1]=='--solve':
        lines=Path(sys.argv[2]).read_text().splitlines(); nv=int(lines[0].split()[2]); C=[tuple(map(int,l.split()[:-1])) for l in lines[1:]]
        print(json.dumps(check_z3(nv,C,5000)),flush=True)
    else:main()
