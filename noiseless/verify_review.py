#!/usr/bin/env python3
"""Read-only inventory and exact scientific replay; no network or publication."""
from pathlib import Path, PurePosixPath
from hashlib import sha256
from tempfile import TemporaryDirectory
import argparse, importlib.util, json, subprocess, sys, re, os
root=Path(__file__).resolve().parent
sys.dont_write_bytecode=True
if not __debug__: raise SystemExit('Do not use python -O; retained audit uses assertions.')

def need(ok,msg):
    if not ok: raise RuntimeError(msg)

def inventory():
    m=json.loads((root/'MANIFEST_SHA256.json').read_text())
    paths=[p for p in root.rglob('*') if p.relative_to(root).parts[0]!='.git']
    need(not (root/'.git').is_symlink() and not any(p.is_symlink() for p in paths), 'symlink')
    names={p.relative_to(root).as_posix() for p in paths if p.is_file()}
    need(names==set(m)|{'MANIFEST_SHA256.json'},'inventory')
    for k,v in m.items():
        p=PurePosixPath(k);need(not p.is_absolute() and '..' not in p.parts and '\\' not in k and ':' not in k,'unsafe path')
        b=(root/k).read_bytes();need(len(b)==v['bytes'] and sha256(b).hexdigest()==v['sha256'],k)
    return len(m)

p=argparse.ArgumentParser(description=__doc__);p.add_argument('--full',action='store_true');a=p.parse_args();count=inventory()
for k,v in json.loads((root/'PROVENANCE.json').read_text()).items():need(sha256((root/k).read_bytes()).hexdigest()==v['sha256'],k+' source')
ref=json.loads((root/'finite_certificate/results/INDEPENDENT_AUDIT.json').read_text())
spec=importlib.util.spec_from_file_location('independent_audit',root/'finite_certificate/code/independent_audit.py'); mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
f=mod.direct_mask_audit(root/'extensions');n=mod.negative_audit(root/'extensions',root/'construction',root/'small_orders');
# Convert tuples to their JSON representation before comparing.
need(json.loads(json.dumps(f))==ref['finite_certificate'],'mask/symmetry audit');need(json.loads(json.dumps(n))==ref['negative_controls_and_formulas'],'negative controls')
out={'status':'PASS','inventory_entries':count,'mask_and_symmetry_recomputed':True,'negative_controls_and_bounds_recomputed':True,'finite_certificate':f,'full_exact_search':False,'scope':'Computer-assisted finite replay; not formal proof or human approval'}
if a.full:
    with TemporaryDirectory(prefix='rpr_reviewer_') as td:
        d=Path(td);code=root/'finite_certificate/code';exe=d/'search';test=d/'test'
        subprocess.run(['g++','-O3','-std=c++17',str(code/'search5_hardened.cpp'),'-o',str(exe)],check=True)
        subprocess.run(['g++','-O3','-std=c++17',str(code/'test_hardened.cpp'),'-o',str(test)],check=True)
        t=subprocess.run([str(test)],capture_output=True,check=True);need(t.stdout==(root/'finite_certificate/results/HARDENED_BOUNDARY_TEST.log').read_bytes(),'regression output')
        import concurrent.futures
        def run(r):
            q=subprocess.run([str(exe),str(root/'extensions/results/n5_all_constraints.txt'),str(r)],capture_output=True,check=True)
            need(q.stdout==(root/f'finite_certificate/results/hardened_{r}.log').read_bytes(),'root log '+str(r));return int(re.search(rb'nodes=(\d+)',q.stdout).group(1))
        with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:counts=list(pool.map(run,(0,1,11)))
        out.update(full_exact_search=True,roots=[0,1,11],nodes=counts,total_nodes=sum(counts))
need(inventory()==count,'post-replay inventory');print(json.dumps(out,indent=2))
