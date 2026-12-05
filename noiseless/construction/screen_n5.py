"""Bounded feasibility search; solver status is NOT an exact infeasibility certificate."""
import itertools as it,json,sys,time
from pathlib import Path
import numpy as np
import scipy
from scipy.optimize import milp, LinearConstraint, Bounds
import scipy.sparse as sp
import rpr

def main(output):
    n=5;ps=np.array(list(it.permutations(range(n))),dtype=np.int16);R=[(*a,*b) for a,b in it.product(it.combinations(range(n),2),repeat=2)]
    ys=np.stack([((ps[:,a:b]>=c)&(ps[:,a:b]<d)).sum(axis=1) for a,b,c,d in R],axis=1);i,j=np.triu_indices(len(ps),1);X=np.unique(ys[i]!=ys[j],axis=0).astype(float)
    # Dihedral symmetries of each cyclic cut axis, plus transposition, allow at least
    # one selected rectangle to be moved to one of these three canonical types.
    types=[(0,1,0,1),(0,1,0,2),(0,2,0,2)];v=np.array([r in types for r in R],dtype=float)
    A=sp.csr_matrix(np.vstack((X,v,np.ones(len(R)))));lo=np.r_[np.ones(len(X)),1,9];hi=np.r_[np.full(len(X)+1,np.inf),9]
    t=time.monotonic();z=milp(np.zeros(len(R)),integrality=np.ones(len(R)),bounds=Bounds(0,1),constraints=LinearConstraint(A,lo,hi),options={'time_limit':15,'mip_rel_gap':0.0});sel=[]
    if z.x is not None:
        sel=[r for r,x in zip(R,z.x) if x>0.5];assert len(sel)==9 and len({rpr.measure(p,sel) for p in it.permutations(range(n))})==120
    out={'n':n,'target_queries':9,'candidate_rectangles':len(R),'pair_constraints':len(X),'symmetry_representatives':types,'solver':'SciPy/HiGHS','scipy_version':scipy.__version__,'time_limit_seconds':15,'elapsed_seconds':time.monotonic()-t,'solver_status':int(z.status),'solver_message':z.message,'feasible_witness':sel,'independent_signature_check':bool(sel),'exact_infeasibility_certificate':False,'mathematical_bounds_if_no_witness':[9,10]}
    Path(output).write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':main(sys.argv[1])
