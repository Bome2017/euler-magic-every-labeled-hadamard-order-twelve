# Replay driver for the reproducibility supplement of
# "Rational Separating Curves at Every Labeled Order-Twelve Hadamard Matrix and Low-Rank Obstructions to Polar Descent".
# Default: verify manifests and pinned inputs, re-verify every archived census certificate in the sample, and run the
# exact checks of the rank-four frame (Theorem 6.1). --quick re-verifies only six certificate files.
# --build-census additionally compiles ex12flag.c and runs one slice of the original census (sigma 0, first column 0;
# 39,916,800 labelings; about 8 minutes on one core), compares its summary with the archived run and re-verifies its
# fresh certificates and frame changes. The two-component census of the independent audit has its own replay script.
# --note36 MODE runs the completed note 36 audit (independent-review/phase6ae-audit, Appendix A, Section 6.3 and the
# escape experiment) in a temporary copy with its own wrapper: records (default), exact (about 40 seconds) or full
# (about 6 minutes; includes the escape replay with the count-sentinel correction for the appended erratum row).
# --note36 none skips it.
import argparse, hashlib, os, subprocess, sys, tarfile, tempfile, shutil
HERE=os.path.dirname(os.path.abspath(__file__))
PIN={'inputs/h12.txt':'1ab192c11e2b667843223e172dfb2017c8bdb70581c57db6f7c34f34962c47d1',
     'inputs/sig.txt':'fa5df948cee855a1664a4cacf04b396a622e39406cd299d116b81205a20293f9',
     'inputs/sigma_reps.json':'2f622e95553dc6c2ec3d26e32317da5431e00977b7dcfbc8e4271627fa007517',
     'inputs/unresolved.json':'ab09acf05269d71fb4728ffe7ad2380e3e70b3cd57eb6c49e19ddac44e555288'}
def sha(p): return hashlib.sha256(open(p,'rb').read()).hexdigest()
def step(msg): print('==',msg,flush=True)
def run(args,cwd):
    r=subprocess.run([sys.executable,'-I','-B']+args,cwd=cwd); assert r.returncode==0, f'failed: {args}'
def manifest(path):
    base=os.path.dirname(path); n=0
    for line in open(path):
        h,f=line.rstrip('\n').split('  ',1); f=f.lstrip('*')
        assert sha(os.path.join(base,f))==h, f'hash mismatch: {f}'; n+=1
    return n
ap=argparse.ArgumentParser(); ap.add_argument('--quick',action='store_true'); ap.add_argument('--build-census',action='store_true')
ap.add_argument('--note36',choices=['records','exact','full','none'],default='records')
a=ap.parse_args()
step('supplement manifest'); print(manifest(os.path.join(HERE,'SHA256SUMS')),'files match SHA256SUMS')
for d in sorted(os.listdir(os.path.join(HERE,'independent-review'))):
    m=os.path.join(HERE,'independent-review',d,'SHA256SUMS')
    if os.path.exists(m): print(d,':',manifest(m),'files match the audit manifest')
step('pinned inputs')
for f,h in PIN.items(): assert sha(os.path.join(HERE,f))==h, f; print('ok',f,h[:16])
step('rank-four frame, Theorem 6.1 (a)-(e), exact')
run(['check_frame.py'],os.path.join(HERE,'obstruction'))
run(['dump_forms.py','--check'],os.path.join(HERE,'obstruction'))
step('rank-four frame, hypotheses of (f) at a recorded probe, exact')
run(['witness.py',open(os.path.join(HERE,'inputs','row73493.json')).read().strip()],os.path.join(HERE,'obstruction'))
step('census certificates (sample archived from the original run)')
tmp=tempfile.mkdtemp()
try:
    with tarfile.open(os.path.join(HERE,'census','ex12_certificates_sample.tar.xz')) as t:
        for m in t.getmembers(): assert m.isfile() and '/' not in m.name and not m.name.startswith('.')
        t.extractall(tmp)
    files=sorted(os.path.join(tmp,f) for f in os.listdir(tmp))
    if a.quick: files=[f for f in files if os.path.basename(f) in ('cert_s0_f0.txt','fallback_s0_f0.txt','cert_s2_f5.txt','fallback_s2_f5.txt','cert_s4_f11.txt','fallback_s4_f11.txt')]
    run(['verify_cert.py']+files,os.path.join(HERE,'census'))
    if a.build_census:
        step('original census engine, one slice (sigma 0, first column 0)')
        cc=os.environ.get('CC','cc'); exe=os.path.join(tmp,'ex12flag')
        subprocess.run([cc,'-O2','-o',exe,os.path.join(HERE,'census','ex12flag.c')],check=True)
        for f in ('h12.txt','sig.txt'): shutil.copy(os.path.join(HERE,'inputs',f),tmp)
        out=subprocess.run([exe,'0','0'],cwd=tmp,check=True,capture_output=True,text=True).stdout.strip()
        exp=open(os.path.join(HERE,'census','ex12flag_s0_f0.expected')).read().strip()
        print(out); assert out==exp, 'slice summary differs from the archived run'; print('slice summary identical to the archived run')
        run(['verify_cert.py',os.path.join(tmp,'cert_s0_f0.txt'),os.path.join(tmp,'fallback_s0_f0.txt')],os.path.join(HERE,'census'))
finally: shutil.rmtree(tmp)
if a.note36!='none':
    step('note 36 audit (Appendix A, Section 6.3, escape experiment), mode '+a.note36)
    tmp=tempfile.mkdtemp()
    try:
        d=os.path.join(tmp,'phase6ae-audit'); shutil.copytree(os.path.join(HERE,'independent-review','phase6ae-audit'),d)
        r=subprocess.run(['bash',os.path.join(d,'replay.sh'),'--'+a.note36]); assert r.returncode==0,'note 36 audit replay failed'
    finally: shutil.rmtree(tmp)
print('ALL CHECKS PASSED')
