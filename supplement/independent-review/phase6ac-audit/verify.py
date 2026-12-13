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
assert sha256((root/'inputs/SHA256SUMS').read_bytes()).hexdigest()=='83d1708244872371fd0e1acb5a71be14a85db2602224e2fade3bd224d6492f83'
assert verify(root/'inputs')==28
for name,h in [
    ('scripts/A28/h12.txt','4fb49b0321ed351bb6787ea18da6ca065927d38a'),
    ('scripts/A28/sig.txt','43e9c50980da68c5eb01a7564059c33e0209757b'),
    ('previous/exceptions.txt.xz','fff0e8addfa6ab5bdbee8755c31d991f8642fd45'),
    ('previous/index.txt','6fe51c7351c8aae0445eb06184b13e4298cb41bb'),
    ('notes/34_octonion_reduction_and_simple_spectrum.md','13c3d866a8f3927a5801af00903bfb8d503241d3'),
    ('handoff/codex_audit_phase6ac.md','0cc61731f7faaa13884f916c68e9a2832ad72a2e')]:
    assert blob(root/'inputs'/name)==h,name
print('PASS 28 pinned input hashes and six Git blob identities')
