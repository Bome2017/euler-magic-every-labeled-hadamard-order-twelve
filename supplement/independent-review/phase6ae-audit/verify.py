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
assert sha256((root/'inputs/SHA256SUMS').read_bytes()).hexdigest()=='414cbb5111391591541a470ac5e356558b292ee696f8c48e42f3e99929334678'
assert verify(root/'inputs')==86
for name,h in [
    ('scripts/A28/h12.txt','4fb49b0321ed351bb6787ea18da6ca065927d38a'),
    ('scripts/A28/sig.txt','43e9c50980da68c5eb01a7564059c33e0209757b'),
    ('previous/exceptions.txt.xz','fff0e8addfa6ab5bdbee8755c31d991f8642fd45'),
    ('previous/index.txt','6fe51c7351c8aae0445eb06184b13e4298cb41bb'),
    ('previous/rows.tsv','5153a8a7eb30c225bdeb38dfd11922e1202e981c'),
    ('previous/unresolved.json','d94b8083b4b4b26537ada6c2ee1567fa87e4e62a'),
    ('notes/36_rank_two_restricted_pencils_theorem_C.md','d168d6cba0b666bc5f42ee27e3096cbc15be81ee'),
    ('handoff/codex_audit_phase6ae.md','c27ae3b8637a6d09916c749467a40c217dc3f2d1'),
    ('manuscript/conditional.tex','9c20af2a30e2165b7620d3f425b6e017ec0b2719'),
    ('logs/A35/ident16.log','a9628fe63ddba97e03f370d416e1b60a3c8cf2e6'),
    ('scripts/A35/escape.py','625c1e4c061a5d1ddd9c6e65f0f44f8bd19b7b2f'),
    ('logs/A35/hunt2C/seed3.log','6d289fb781545a2bb81959e153956be0e7399b10')]:
    assert blob(root/'inputs'/name)==h,name
print('PASS 86 pinned input hashes and twelve Git blob identities')
