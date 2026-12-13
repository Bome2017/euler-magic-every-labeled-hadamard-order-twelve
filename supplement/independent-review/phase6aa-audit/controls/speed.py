"""Item 120. Replay the archived speed scripts and check the derivative independently."""
from pathlib import Path
from fractions import Fraction as F
import hashlib, json, math, os, contextlib, runpy, io, tempfile, subprocess, sys

if not __debug__:
    raise RuntimeError('assertions are required')

base=Path(__file__).resolve().parents[1]/'inputs'
scripts=base/'scripts/A30'
logs=base/'logs/A30'
def sha(b):
    return hashlib.sha256(b).hexdigest()
def digest(obj):
    return sha((json.dumps(obj,sort_keys=True,separators=(',',':'))+'\n').encode())
source=(scripts/'mixed_polar_flag_order12.py').read_bytes()
assert sha(source)=='e9bc6156d034f29c99d5e69ca1037cea9dfb705b6a32b6d7a72215b6a7fe2aae'
assert (scripts/'speed_check.py').read_bytes().startswith(source)
assert sha((logs/'speeds_codex.json').read_bytes())=='7d463c1247a324bff37125248f1eeb19e11210244017b8579d292f07caa4215f'
print('PASS exact supplied prefix and 77204dd speed file digest')
with tempfile.TemporaryDirectory() as tmp:
    wd=Path(tmp)
    out=io.StringIO()
    cwd=Path.cwd()
    try:
        os.chdir(wd)
        with contextlib.redirect_stdout(out):
            v=runpy.run_path(str(scripts/'speed_check.py'),run_name='__main__')
    finally:
        os.chdir(cwd)
    stdout=out.getvalue().encode()
    assert stdout.startswith((logs/'upload_run.log').read_bytes())
    assert stdout+b'exit 0\n'==(logs/'speed_check.log').read_bytes()
    a=(wd/'speeds_own.json').read_bytes()
    assert a==(logs/'speeds_own.json').read_bytes()
    (wd/'speeds_codex.json').write_bytes((logs/'speeds_codex.json').read_bytes())
    report=subprocess.check_output([sys.executable,'-I','-B',scripts/'compare_speeds.py'],cwd=wd)
    assert report==(logs/'compare_speeds.log').read_bytes()
    print('PASS archived replay, own JSON, comparison output',report.decode().strip())
C=v['C']
d=math.lcm(*(int(z.q) for z in C))
def hx(x):
    assert int(x)==x
    return format(int(x),'x')
X=v['Cnum']
D=v['Cden']
curve=dict(C=[[int(z*d) for z in r] for r in C.tolist()],d=d,
           num=[list(map(hx,r)) for r in X],den=list(map(hx,D)))
flag={k:list(map(hx,v[k])) for k in ['iv','iw','is_','iu','ell']}
assert digest(curve)=='135f25acdafc6c426b5f47a1d35091f9b4ee241d75c6db8667a1985841b4b0ee'
assert digest(flag)=='421aaf75ab2b9f9826ae7b73c6def80d69d3b1076c70cd89558ec83547c41b7b'
print('PASS curve and flag hashes from 77204dd')
def form(M,x):
    return sum(a*b*m for a,row in zip(x,M,strict=True) for b,m in zip(x,row,strict=True))
def speed(M,base,child,next_tangent):
    # Polarization from evaluations, independent of the script's bilinear helper.
    z=[b+t for b,t in zip(base,next_tangent,strict=True)]
    assert form(M,base)==0 and form(M,child)!=0
    return F(form(M,next_tangent)-form(M,z),form(M,child))
a0=speed(v['iG0'],v['ie'],v['iv'],v['iw'])
a1=speed(v['iG1'],v['iv'],v['iw'],v['is_'])
orig=json.loads(a)
old=json.loads((logs/'speeds_codex.json').read_bytes())
for k,q in [('a0',a0),('a1',a1)]:
    assert q==F(*map(int,orig[k]))==F(int(old[k+'_num'],16),int(old[k+'_den'],16))
    print(k,'bits',q.numerator.bit_length(),q.denominator.bit_length())
speed0=a0*a1
assert speed0 > 0 and speed0.denominator==1 and speed0.numerator.bit_length()==8049
assert D[0]!=0 and len(X[0])==len(X[1])==len(v['iv'])==12
for j,t in enumerate(v['iv']):
    delta=F(X[1][j]*D[0]-X[0][j]*D[1],D[0]**2)
    assert delta==speed0*t
print('PASS all 12 quotient-rule derivatives, speed a0*a1 a positive 8049-bit integer')

# Check the scale-free slope limit in section 2 with the primitive direction.
# Multiply all basis matrices by d^2. The derivative speed cancels from the ratio.
B=[[[int(d*d*M[i,j]) for M in v['A']] for j in range(12)] for i in range(12)]
def project(x):
    return [sum(a*b for a,b in zip(cell,x,strict=True)) for row in B for cell in row]
delta=[int(v['H'][i//12,i%12])*t-d*d*v['iv'][0] for i,t in enumerate(project(v['iv']))]
assert len(set(delta))==144
ss=sorted(delta)
floor=F(min(b-a for a,b in zip(ss,ss[1:])),12*max(map(abs,ss)))
print('exact limiting Delta/F',floor)
print('limiting Delta/F %.12e'%float(floor))
assert F(9855,10**10)<floor<F(9865,10**10)
# Evaluate at reciprocal integers, clearing powers of the parameter first.
lines=(logs/'verify_curve_small_t.log').read_text().splitlines()[-3:]
for k,line in zip([2,4,6],lines,strict=True):
    den=(1<<8240)*10**k
    x=[sum(r[j]*den**(8-i) for i,r in enumerate(X)) for j in range(12)]
    assert sum(z*den**(8-i) for i,z in enumerate(D))
    sq=sorted(y*y for y in project(x))
    z=d**4*sum(y*y for y in x[:4])
    assert sq[0] and len(set(sq))==144 and z==d**4*sum(y*y for y in x[4:])
    flat=F(max(abs(sq[0]-z),abs(sq[-1]-z)),z)
    gap=F(min(b-a for a,b in zip(sq,sq[1:])),12*z)
    assert ('F=%.3e, Delta=%.3e, Delta/F=%.6f'%(flat,gap,gap/flat)) in line
    print('PASS scaled parameter',k,'Delta/F %.12e'%float(gap/flat))
