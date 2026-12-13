"""Self-contained archive integrity and fixed input pins. Run with python3 -I -B."""
from pathlib import Path
from hashlib import sha256,sha1
if not __debug__:raise SystemExit("run with assertions")
root=Path(__file__).resolve().parent
def verify(d):
    seen=set()
    for line in (d/'SHA256SUMS').read_text().splitlines():
        h,name=line.split('  ',1)
        f=d/name
        assert not Path(name).is_absolute() and '..' not in f.parts
        assert f.resolve().is_relative_to(d) and f not in seen and not f.is_symlink()
        assert sha256(f.read_bytes()).hexdigest()==h,f
        seen.add(f)
    assert seen=={f for f in d.rglob('*') if f.is_file() and f!=d/'SHA256SUMS'}
    return len(seen)
def blob(p):
    a=p.read_bytes()
    return sha1(b'blob '+str(len(a)).encode()+b'\0'+a).hexdigest()
print('PASS audit manifest',verify(root))
assert sha256((root/'inputs/SHA256SUMS').read_bytes()).hexdigest()=='6ab973d410f3c725e36ac7ae8f5a82afc2b64b4c19a6cdfb0faba6f0b432f639'
assert verify(root/'inputs')==56
for name,h in [
    ('scripts/A28/h12.txt','4fb49b0321ed351bb6787ea18da6ca065927d38a'),
    ('scripts/A28/sig.txt','43e9c50980da68c5eb01a7564059c33e0209757b'),
    ('previous/exceptions.txt.xz','fff0e8addfa6ab5bdbee8755c31d991f8642fd45'),
    ('notes/33_root_reduction_and_frame_classification.md','993bd956de59ec9b4b85f7b9675e62570f7bf523'),
    ('handoff/codex_audit_phase6ab.md','6fa64f95a9885e168cb02a2dc57cd3eada73b5be')]:
    assert blob(root/'inputs'/name)==h,name
print('PASS 56 input hashes and five fixed Git blob identities')
