"""Offline typecheck of statements. No proof of these propositions is claimed."""
import os, subprocess, hashlib, re, tempfile
from pathlib import Path
base = Path(__file__).resolve().parent
env = dict(os.environ, LEAN_NUM_THREADS='2')
tool = Path(env.get('LEAN_BIN', Path.home()/'.elan/toolchains/leanprover--lean4---v4.32.2/bin'))
env['PATH'] = str(tool) + os.pathsep + env['PATH']
ml = Path(env['MATHLIB_DIR']).resolve()
deps = Path(env.get('MATHLIB_DEPS', ml/'.lake/packages')).resolve()
def run(*cmd, cwd):
    return subprocess.check_output(cmd, cwd=cwd, env=env, stderr=subprocess.STDOUT, text=True).strip()
def require(ok,msg):
    if not ok:
        raise RuntimeError(msg)
version = run('lean','--version',cwd=base)
require('f3b06c705e6c85f5314019d5d3baab0fec5b580c' in version,'Lean pin')
print(version)
libs = []
for name,rev in [('mathlib','905b95818eb32af7874a58b427f50c1711a5e96c')] + [s.split() for s in (base/'dependencies.txt').read_text().splitlines()]:
    path = ml if name=='mathlib' else deps/name
    require(run('git','rev-parse','HEAD',cwd=path)==rev,name+' pin')
    print(name,rev)
    libs.append(str(path/'.lake/build/lib/lean'))
source = (base/'Note34.lean').read_bytes()
print('Note34.lean',hashlib.sha256(source).hexdigest())
names = re.findall(r'^(?:noncomputable )?(?:def|abbrev) (\w+)', source.decode(), re.M)
require(len(names)==11 and len(set(names))==11,'declaration count')
require(not re.search(r'\b(?:axiom|sorry|admit|unsafe|theorem|lemma|opaque)\b',source.decode()),'unexpected declaration or placeholder')
with tempfile.TemporaryDirectory() as t:
    td=Path(t)
    env['LEAN_PATH']=os.pathsep.join([t]+libs)
    (td/'Note34.lean').write_bytes(source)
    (td/'Inspect.lean').write_text('import Note34\n'+''.join('#print axioms Note34.'+n+'\n' for n in names))
    try:
        require(not run('lean','-o','Note34.olean','Note34.lean',cwd=td),'unexpected messages')
        print(run('leanchecker','-v','Note34',cwd=td))
        report=run('lean','Inspect.lean',cwd=td)
    except subprocess.CalledProcessError as exc:
        print(exc.output)
        raise
    print(report)
    lines=report.splitlines()
    require(len(lines)==len(names),'unexpected inspection output')
    for name,line in zip(names,lines):
        expected="'Note34."+name+"' "
        require(line.startswith(expected),'name mismatch')
        if line==expected+'does not depend on any axioms':continue
        match=re.fullmatch(r'depends on axioms: \[(.+)\]',line[len(expected):])
        require(match and set(match[1].split(', ')) <= {'propext','Classical.choice','Quot.sound'},line)
print('PASS statements typechecked and definitions replayed. Zero theorem proofs.')
