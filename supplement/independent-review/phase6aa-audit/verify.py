"""Self-contained archive integrity, file inventory and fixed-input identity."""
from pathlib import Path
from hashlib import sha256,sha1
if not __debug__:raise SystemExit("run with assertions")
root=Path(__file__).resolve().parent
def verify(d):
    seen=set()
    for s in (d/'SHA256SUMS').read_text().splitlines():
        h,name=s.split('  ',1)
        path=d/name
        assert not path.is_symlink() and not Path(name).is_absolute() and '..' not in path.parts
        assert path.resolve().is_relative_to(d) and path not in seen
        assert sha256(path.read_bytes()).hexdigest()==h,path
        seen.add(path)
    assert seen=={p for p in d.rglob('*') if p.is_file() and p!=d/'SHA256SUMS'}
    return len(seen)
def blob(p):
    a=p.read_bytes()
    return sha1(b'blob '+str(len(a)).encode()+b'\0'+a).hexdigest()
print('PASS audit manifest',verify(root))
assert verify(root/'inputs')==45
for name,h in [('h12.txt','4fb49b0321ed351bb6787ea18da6ca065927d38a'),
               ('sig.txt','43e9c50980da68c5eb01a7564059c33e0209757b'),
               ('sigma_reps.json','4b8066fe6208b80a5be0fb6da651a3b1bf1b1f1b')]:
    assert blob(root/'inputs/scripts/A28'/name)==h
print('PASS 45 source inputs and representative Git blob identities')
