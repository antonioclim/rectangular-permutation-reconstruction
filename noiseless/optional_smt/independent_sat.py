#!/usr/bin/env python3
'''Independent direct rectangle-count CNF/PB encoding. Native Z3 via C API. No prior code imported. A solver UNSAT is cross-validation, not an independently checked proof trace.''' 
import ctypes as C, ctypes.util, itertools, json, pathlib, sys, time, hashlib
P=list(itertools.permutations(range(5))); Q=[(*a,*b) for a,b in itertools.product(itertools.combinations(range(5),2),repeat=2)]
sigs=[tuple(sum(c<=p[i]<d for i in range(a,b)) for a,b,c,d in Q) for p in P]
clauses=sorted(set(tuple(i for i,(a,b) in enumerate(zip(u,v)) if a!=b) for u,v in itertools.combinations(sigs,2)),key=lambda t:(len(t),t))
assert len(clauses)==6040 and all(clauses)
# No symmetry reduction or structural pruning in primary formulation. Root variants diagnostic only.
root=pathlib.Path(__file__).parent
head=['(set-logic QF_FD)']+[f'(declare-const x{i} Bool)' for i in range(100)]
base=head+['(assert (or '+' '.join(f'x{i}' for i in c)+'))' for c in clauses]
lib=C.CDLL(ctypes.util.find_library('z3') or 'libz3.so.4')
lib.Z3_mk_config.restype=C.c_void_p
lib.Z3_set_param_value.argtypes=[C.c_void_p,C.c_char_p,C.c_char_p]
lib.Z3_mk_context.argtypes=[C.c_void_p];lib.Z3_mk_context.restype=C.c_void_p
lib.Z3_del_config.argtypes=[C.c_void_p];lib.Z3_del_context.argtypes=[C.c_void_p]
lib.Z3_eval_smtlib2_string.argtypes=[C.c_void_p,C.c_char_p];lib.Z3_eval_smtlib2_string.restype=C.c_char_p
lib.Z3_get_full_version.restype=C.c_char_p
mode=sys.argv[1] if len(sys.argv)>1 else 'global9';timeout=int(sys.argv[2]) if len(sys.argv)>2 else 30000
budget=10 if mode=='witness10' else 9
extra=[]
if mode.startswith('root'):extra=[f'(assert x{int(mode[4:])})']
if mode=='witness10':
 witness=[(0,1,0,3),(0,2,1,2),(0,3,1,4),(1,2,1,4),(1,3,0,2),(1,3,1,4),(1,4,0,3),(1,4,2,4),(2,4,0,3),(3,4,1,3)]
 S=set(Q.index(q) for q in witness); assert len({tuple(s[i] for i in S) for s in sigs})==120
 extra=[f'(assert {"x"+str(i) if i in S else "(not x"+str(i)+")"})' for i in range(100)]
expr='\n'.join([f'(set-option :timeout {timeout})']+base+[f'(assert ((_ at-most {budget}) '+ ' '.join(f'x{i}' for i in range(100))+'))']+extra+['(check-sat)','(get-info :reason-unknown)'])+'\n'
(root/(mode+'.smt2')).write_text(expr)
config=lib.Z3_mk_config();ctx=lib.Z3_mk_context(config);lib.Z3_del_config(config);t=time.monotonic();result=lib.Z3_eval_smtlib2_string(ctx,expr.encode()).decode();sec=time.monotonic()-t;lib.Z3_del_context(ctx)
receipt=dict(mode=mode,solver=lib.Z3_get_full_version().decode(),timeout_ms=timeout,variables=100,distinct_separation_clauses=6040,budget=budget,additional_constraints=len(extra),result=result.strip(),seconds=round(sec,3),input_sha256=hashlib.sha256(expr.encode()).hexdigest(),scope='Exact SMT Boolean/cardinality formulation. Solver result only; no proof trace checked.')
(root/(mode+'.json')).write_text(json.dumps(receipt,indent=2)+'\n');print(json.dumps(receipt,indent=2),flush=True)
