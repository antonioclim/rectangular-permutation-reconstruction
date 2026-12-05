#!/usr/bin/env python3
"""Read-only evidence replay. No network or publication."""
import argparse, hashlib, importlib.util, json, stat, subprocess, sys, tempfile, zipfile
from pathlib import Path, PurePosixPath
sys.dont_write_bytecode=True
if not __debug__: raise SystemExit('Do not use python -O')
ROOT=Path(__file__).resolve().parent
TESTS={'test_robust.py':'ROBUST_TESTS.json','test_pair_decoder.py':'PAIR_DECODER_TESTS.json','test_cut_witness.py':'CUT_WITNESS_TESTS.json','audit_m5.py':'M5_ADVERSARIAL_TESTS.json','r2_odd_cycles.py':'R2_ODD_CYCLES.json'}
def need(ok,msg):
    if not ok: raise ValueError(msg)
def read(p): return json.loads(p.read_text(encoding='utf-8'))
def digest(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def inventory():
    m=read(ROOT/'MANIFEST_SHA256.json'); actual={}
    need(not (ROOT/'.git').is_symlink(),'Git symlink')
    for p in ROOT.rglob('*'):
        if p.relative_to(ROOT).parts[0]=='.git': continue
        need(not p.is_symlink(),'symlink')
        if p.is_file() and p!=ROOT/'MANIFEST_SHA256.json':actual[p.relative_to(ROOT).as_posix()]=p
    need(set(actual)==set(m),'inventory mismatch'); need(len({x.casefold() for x in m})==len(m),'case collision')
    for k,p in actual.items():need(m[k]=={'bytes':p.stat().st_size,'sha256':digest(p)},'hash/size '+k)
    licences=read(ROOT/'LICENSE_MAP.json'); need(set(licences)==set(m)|{'MANIFEST_SHA256.json'},'licence inventory')
    for k,v in read(ROOT/'PROVENANCE.json')['files'].items():need(k in actual and digest(actual[k])==v['sha256'],'provenance '+k)
    legacy=read(ROOT/'noiseless/MANIFEST_SHA256.json');need({k.removeprefix('noiseless/') for k in m if k.startswith('noiseless/')}==set(legacy)|{'MANIFEST_SHA256.json'},'noiseless inventory')
    for k,v in legacy.items():need(m['noiseless/'+k]==v,'noiseless evidence '+k)
    return len(m)
def run(cmd,cwd):return subprocess.run(cmd,cwd=cwd,check=True,capture_output=True,text=True,timeout=900)
def main():
    a=argparse.ArgumentParser(description=__doc__);a.add_argument('--integrity-only',action='store_true');a.add_argument('--full',action='store_true');args=a.parse_args();need(not (args.full and args.integrity_only),'choose one verification mode')
    count=inventory()
    sp=importlib.util.spec_from_file_location('cnf',ROOT/'robust/code/n5_cnf.py');cnf=importlib.util.module_from_spec(sp);sp.loader.exec_module(cnf)
    nv,C,roots,witness,masks=cnf.instance();need(nv==1055 and masks==6040 and len(C)+1==8032,'CNF parameters')
    for root in roots:
        clauses=C+[(root,)];text=f'p cnf {nv} {len(clauses)}\n'+''.join(' '.join(map(str,c))+' 0\n' for c in clauses)
        need((ROOT/f'robust/results/n5_cnf/root_{root-1}.cnf').read_text(encoding='ascii')==text,'CNF root '+str(root-1))
    n=read(ROOT/'robust/results/N5_CNF_ATTEMPT.json');need(n['proof_certificate'] is False and all(json.loads(x['stdout'])['answer'].startswith('unknown') for x in n['roots']),'SAT receipt')
    out={'status':'PASS','inventory_entries':count,'noiseless_manifest_entries':len(read(ROOT/'noiseless/MANIFEST_SHA256.json')),'CNF_roots_regenerated':[x-1 for x in roots],'CNF_status':'UNKNOWN; NO_PROOF_CERTIFICATE','replay':{}}
    if not args.integrity_only:
        for script,result in TESTS.items():
            c=run([sys.executable,'-B',str(ROOT/'robust/code'/script)],ROOT)
            need(json.loads(c.stdout)==read(ROOT/'robust/results'/result),'R1 replay '+script);out['replay'][script]='EXACT_JSON_MATCH'
        q=ROOT/'noiseless';cmd=[sys.executable,'-B',str(q/'verify_review.py')]+(['--full'] if args.full else [])
        result=json.loads(run(cmd,q).stdout);need(result['status']=='PASS','noiseless replay');out['replay']['noiseless']=result
    need(inventory()==count,'post-verification inventory');print(json.dumps(out,indent=2))
if __name__=='__main__':main()
