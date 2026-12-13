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
assert sha256((root/'inputs/SHA256SUMS').read_bytes()).hexdigest()=='62a5e905e14fe269b57c28e02d47093e0f50a16c99c46659c37453418a291ee2'
assert verify(root/'inputs')==28
for name,h in [
    ('scripts/A28/h12.txt','4fb49b0321ed351bb6787ea18da6ca065927d38a'),
    ('scripts/A28/sig.txt','43e9c50980da68c5eb01a7564059c33e0209757b'),
    ('previous/exceptions.txt.xz','fff0e8addfa6ab5bdbee8755c31d991f8642fd45'),
    ('previous/index.txt','6fe51c7351c8aae0445eb06184b13e4298cb41bb'),
    ('previous/rows.tsv','5153a8a7eb30c225bdeb38dfd11922e1202e981c'),
    ('notes/35_restricted_net_theorems_A_B.md','9d8f1604fb07c93cbd4ca43117561819b3fddb49'),
    ('handoff/codex_audit_phase6ad.md','6f3a0674eaa4c09de51e00b5fa8c27ef5d41a4c8'),
    ('scripts/A34/hunt2B.py','cca9c77e99875ce7bfadb06e89e0197a11276fa5'),
    ('logs/A34/hunt2B.log','4a9c4985f8624eb84126380ac499d3bb95a5c2c4')]:
    assert blob(root/'inputs'/name)==h,name
print('PASS 28 pinned input hashes and nine Git blob identities')
