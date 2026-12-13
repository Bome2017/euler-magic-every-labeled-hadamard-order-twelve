"""Verify the 12,000 archived flag certificates or a flat directory of all 150,783 records.
Requires Python 3.10+, a C++17 compiler and undefined-behavior sanitizer support."""
from pathlib import Path
from hashlib import sha256
from itertools import product
from math import factorial
import argparse, os, re, subprocess, tarfile, tempfile
if not __debug__:raise RuntimeError("Run with assertions enabled")
here=Path(__file__).resolve().parent
src=here.parent/'inputs'
log=src/'logs/A30'
base=src/'scripts/A28'
archive=log/'ex12_certificates_sample.tar.xz'
P=1000003
I=list(range(12))
jobs=list(product(range(5),range(12)))
per_job=factorial(11)
stride=100000
samples=set(range(0,per_job,stride))
def marker(n):
    return sha256(n.read_bytes()).hexdigest()

def counts_of(line):
    pat=r'sigma (\d+) first (\d+): fallback_frames (\d+) labelings (\d+) nonregular (\d+) pass_first_try (\d+) pass_after_retry (\d+) FAIL (\d+) \| failed attempts by stage gradient (\d+) G0v (\d+) rank4 (\d+) BG0w (\d+) childeval (\d+) rankJw (\d+) rankG1v (\d+)'
    m=re.fullmatch(pat,line);assert m
    i,j,*counts=map(int,m.groups())
    return i,j,counts

def coverage():
    assert marker(base/'h12.txt')=='1ab192c11e2b667843223e172dfb2017c8bdb70581c57db6f7c34f34962c47d1'
    assert marker(base/'sig.txt')=='fa5df948cee855a1664a4cacf04b396a622e39406cd299d116b81205a20293f9'
    assert marker(archive)=='6a41fc7e47d579e9142f924b9a65dfc4bae69c35e2e0413b03da326ac18d0b66'
    assert [tuple(map(int,s.split())) for s in (src/'scripts/A30/jobs.txt').read_text().splitlines()]==jobs
    cases={}
    for line in (log/'ex12flag.log').read_text().splitlines():
        i,j,counts=counts_of(line)
        assert (i,j) in jobs and (i,j) not in cases
        f,total,nonreg,initial,retried,fail,*stages=counts
        assert fail==nonreg==0 and total==initial+retried==per_job
        assert 100<=f<=retried<=sum(stages)
        cases[i,j]=counts
    assert sorted(cases)==jobs
    totals=list(map(sum,zip(*cases.values(),strict=True)))
    assert totals==[126784,2395008000,0,2394876433,131567,0,124320,2420,14912,7099,0,128,0]
    rev=(log/'ex12_verify_certificates.log').read_text().splitlines()
    assert len(rev)==10 and rev[1::2]==['exit 0']*5
    chunks=[int(re.fullmatch(r'certificates re-verified (\d+)',s).group(1)) for s in rev[::2]]
    assert sum(chunks)==150783==totals[0]+23999
    print('PASS logs: 60 distinct jobs, all total and outcome counts; verification batches sum to',sum(chunks))
    print('stride slots',len(samples)*len(jobs),'logged implicit identity rows by subtraction',sum(chunks)-totals[0])
    return {key:c[0] for key,c in cases.items()}

def name(i,j,fb):
    return ('fallback' if fb else 'cert')+f'_s{i}_f{j}.txt'

def load_sample():
    expected={name(i,j,fb) for i,j in jobs for fb in (0,1)}
    data={}
    with tarfile.open(archive,'r:xz') as t:
        for m in t:
            assert m.isfile() and m.name in expected and m.name not in data and 0<m.size<100000
            b=t.extractfile(m).read()
            assert b.endswith(b'\n') and len(b.splitlines())==100
            data[m.name]=b
    assert set(data)==expected
    return data

# Use a canonical integer grammar. A lexical match alone does not check the ranges.
def numbers(s,n,tag='',kind='residue'):
    fields=s.split(' ')
    if tag:assert fields.pop(0)==tag
    assert len(fields)==n
    a=list(map(int,fields))
    assert all(str(x)==z for x,z in zip(a,fields))
    if kind=='sign':assert all(x in (-1,1) for x in a)
    elif kind=='perm':assert sorted(a)==I
    else:assert all(0<=x<P for x in a)
    return a

def parse(b,i,j,fb):
    assert b.endswith(b'\n') and not b.endswith(b'\r\n')
    parts=b[:-1].decode('ascii').split(' | ')
    assert len(parts)==6+fb
    if fb:
        pi,cc,sign=parts[:3]
        C=numbers(cc,12,'pi','perm')
        s=numbers(sign,12,'s','sign')
    else:
        assert parts[0]==f'{i} {j}'
        pi=parts[1]; C=I; s=[1]*12
    pi=numbers(pi,12,kind='perm')
    assert pi[0]==j
    m=rank=0
    # Zero-based lexicographic rank within the job, by accumulating smaller suffix images.
    for q,z in enumerate(pi[:0:-1]):
        rank+=(m&((1<<z)-1)).bit_count()*factorial(q)
        m|=1<<z
    assert 0<=rank<per_job
    if not fb:assert rank in samples
    v,w,r,a=[numbers(t,k,l) for t,k,l in zip(parts[-4:],(12,12,9,2),('v','w','R','a'))]
    return rank,[i,j,fb]+pi+C+s+v+w+r+a

def negative(sampleset):
    c=sampleset[name(0,0,0)].splitlines(keepends=True)[0]
    f=sampleset[name(0,0,1)].splitlines(keepends=True)[0]
    cases=[]
    def replace(row,pos,index,value):
        words=row.split(b' | ')
        field=words[pos].split()
        field[index]=value
        words[pos]=b' '.join(field)
        return b' | '.join(words)
    cases.append((c[:-1],0))
    cases.append((replace(c,1,0,b'1'),0)) # Duplicate column
    cases.append((replace(f,2,1,b'0'),1))
    cases.append((replace(f,1,1,f.split(b' | ')[1].split()[2]),1))
    cases.append((replace(f,3,1,b'1000003'),1))
    cases.append((c.replace(b'0 0 | ',b'0 1 | ',1),0))
    cases.append((c.replace(b' 10 11 | v ',b' 11 10 | v ',1),0))
    for data,fb in cases:
        try:parse(data,0,0,fb)
        except (AssertionError,ValueError):continue
        raise AssertionError('negative accepted')
    print('PASS seven parser controls including truncation, frame validity, residue range and stride')

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--full',type=Path,help='flat folder with all cert_s*_f*.txt and fallback_s*_f*.txt files')
    args=parser.parse_args()
    counts=coverage();data=load_sample()
    negative(data)
    n=150783 if args.full else 12000
    if args.full:
        got={p.name for mask in ('cert_s*_f*.txt','fallback_s*_f*.txt') for p in args.full.glob(mask)}
        assert got==set(data)
    out_hash=sha256();nfb=ncert=0
    absent=[]
    with tempfile.TemporaryDirectory() as td:
        tmp=Path(td); file=tmp/'stream'
        with file.open('w',encoding='ascii') as out:
            print((base/'h12.txt').read_text(),file=out)
            print((base/'sig.txt').read_text(),file=out)
            print(n,file=out)
            for i,j in jobs:
                visited=[]
                for fb in (0,1):
                    key=name(i,j,fb)
                    b=(args.full/key).read_bytes() if args.full else data[key]
                    assert b.startswith(data[key])
                    out_hash.update(key.encode()+b'\0'+b+b'\0')
                    R=[]
                    for nr,line in enumerate(b.splitlines(keepends=True),1):
                        try:q,a=parse(line,i,j,fb)
                        except Exception as ex:raise ValueError((key,nr)) from ex
                        assert not R or R[-1]<q,(key,nr)
                        R.append(q)
                        out.write(' '.join(map(str,a))+'\n')
                    if not args.full:assert len(R)==100
                    if fb:
                        if args.full:assert len(R)==counts[i,j]
                        nfb+=len(R)
                    else:
                        if not args.full:assert R==sorted(samples)[:100]
                        ncert+=len(R)
                    visited.append(set(R))
                assert visited[0].isdisjoint(visited[1])
                if args.full:
                    assert samples-visited[0]==samples&visited[1]
                    absent.extend((i,j,r) for r in samples-visited[0])
        assert (nfb,ncert)==((126784,23999) if args.full else (6000,6000))
        print('PASS 120 stored prefixes. Parsed identity / fallback:',ncert,nfb)
        if args.full:
            assert len(absent)==1
            print('exact full stride coverage; slot occupied by fallback (sigma, first, zero-based job rank)',absent[0])
        print('canonical stream SHA-256',out_hash.hexdigest(),flush=True)
        exe=tmp/'checker'
        subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O2','-Wall','-Wextra','-Werror',
                       '-fsanitize=undefined','-fno-sanitize-recover=all',here/'checker.cpp','-o',exe],check=True)
        with file.open('rb') as stream:subprocess.run([exe],stdin=stream,check=True)
if __name__=='__main__':main()
