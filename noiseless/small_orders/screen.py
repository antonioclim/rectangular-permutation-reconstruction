import itertools as it,numpy as np, scipy.sparse as sp, json, time
from scipy.optimize import milp,LinearConstraint,Bounds
from pathlib import Path
D=Path(__file__).parent
for n in (2,3,4,5):
 p=np.array(list(it.permutations(range(n))),dtype=np.int16); intervals=list(it.combinations(range(n),2)); rects=[(a,b,c,d) for (a,b),(c,d) in it.product(intervals,repeat=2)]
 # cuts 0..n-1, intervals [a,b); complements allowed by fixed marginals.
 ans=np.stack([((p[:,a:b]>=c)&(p[:,a:b]<d)).sum(axis=1) for a,b,c,d in rects],axis=1)
 i,j=np.triu_indices(len(p),1);mat=np.unique(ans[i]!=ans[j],axis=0);assert mat.any(axis=1).all()
 start=time.monotonic();res=milp(np.ones(len(rects)),integrality=np.ones(len(rects)),bounds=Bounds(0,1),constraints=LinearConstraint(sp.csr_matrix(mat,dtype=np.float64),1,np.inf),options={'time_limit':12,'mip_rel_gap':0.0});sel=np.where(res.x>.5)[0] if res.x is not None else []
 out={'n':n,'perms':len(p),'queries':len(rects),'distinct_pair_constraints':len(mat),'solver_status':res.status,'message':res.message,'bound':getattr(res,'mip_dual_bound',None),'obj':res.fun,'sel':[rects[k] for k in sel],'seconds':time.monotonic()-start};print(out,flush=True)
 if len(sel):assert len(np.unique(ans[:,sel],axis=0))==len(p)
 (D/f'screen_{n}.json').write_text(json.dumps(out,indent=2)+'\n')
