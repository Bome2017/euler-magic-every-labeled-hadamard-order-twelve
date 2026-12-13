"""Cross-check deterministic independent census outputs, exact frame exceptions and original logs."""
from pathlib import Path
from collections import Counter
from hashlib import sha256
from math import factorial
import sys,lzma,re,tarfile
if not __debug__:raise SystemExit("assertions required")
here=Path(__file__).resolve().parent
log=here.parent/'inputs/logs/A30'
B=here.parent/'inputs/scripts/A28'
N=factorial(11)
def must(p,s):
    m=re.fullmatch(p,s);assert m,s
    return list(map(int,m.groups()))
def lex(t):
    assert sorted(t)==list(range(12))
    return sum(sum(a<j for a in t[k+1:])*factorial(11-k) for k,j in enumerate(t) if k)
def read_exceptions():
    d=lzma.decompress((here/'exceptions.txt.xz').read_bytes())
    assert sha256(d).hexdigest()=='6eab731b0473f60f61bc046178a2ea293d1281da1a1280e29fe142c63f8c4b07'
    assert d==b''.join(sorted(d.splitlines(keepends=True)))
    return d
def coverage():
    byjob={(i,j):set() for i in range(5) for j in range(12)}
    for row in read_exceptions().splitlines():
        i,*x=map(int,row.split()); r=lex(x)
        rr=byjob[i,x[0]]
        assert r not in rr
        rr.add(r)
    return byjob
def summary(folder,field,exceptions):
    total=Counter()
    note={}
    for line in (log/'ex12flag.log').read_text().splitlines():
        z=list(map(int,re.findall(r'\d+',line.split('|')[0])))
        i,j,k,t,r,a,b,f=z
        assert (i,j) not in note and (r,f)==(0,0) and t==N==a+b and len(exceptions[i,j])==k
        note[i,j]=k
    assert len(note)==60
    for i in range(5):
        lines=(folder/f'{i}.log').read_text().splitlines()
        assert len(lines)==16
        si,b,h,m,c,g=must(r'sigma (\d+) subsets (\d+) cache hits (\d+) misses (\d+) replacements (\d+) full_regular_check (\d+)',lines[0])
        assert i==si and b==495 and h+m==495*40320 and g==0
        total.update(tails=h+m,hits=h,misses=m,collisions=c)
        counts=list(map(int,lines[1].split()[1:]))
        assert len(counts)==6 and sum(counts)==h+m
        groups={}
        for o in range(2):
            a,eq,reuse,checks=must(r'orientation (\d+) equal_prefix_pairs (\d+) identical_results_reused (\d+) full_checks (\d+)',lines[2+o])
            assert a==o and eq==159304320 and reuse+checks==24*sum(counts[1:])
            if field==10007:assert (h,reuse)==(0,0)
            groups[o]=Counter(reused=reuse,checks=checks)
        for j,s in enumerate(lines[4:]):
            fmt=r'first (\d+) total (\d+) regular (\d+) oct (\d+)'
            for sign in ('positive','negative'):
                fmt+=f' {sign}'+r' fixed (\d+) fallback (\d+) max (\d+) failed (\d+) stages'+5*r' (\d+)'
            index,n,r,octs,*d=must(fmt,s)
            assert j==index and n==N==r
            total.update(seen=n,regular=r,oct=octs)
            for o in range(2):
                fixed,more,ma,failed,*stage=d[o*9:(o+1)*9]
                assert n==octs+fixed+more and not failed and 1<=ma<=32
                assert sum(stage)==more
                if not o:assert more==note[i,j]
                groups[o].update(ok=octs+fixed,extras=more,failed=failed,oct=octs)
                total['maximum'+str(o)]=max(total['maximum'+str(o)],ma)
        for o,z in groups.items():
            assert z['oct']==24*counts[0] and z['ok']+z['extras']==factorial(12)
            total.update({k+str(o):v for k,v in z.items()})
        print('p',field,'sigma',i,'oct families',counts[0],'positive/negative changes',groups[0]['extras'],groups[1]['extras'])
    assert total['regular']==total['seen']==2395008000 and total['extras0']==126784
    print('p',field,'regular',total['regular'],'eight-coordinate suffice',total['oct'])
    print('tail requests',total['tails'],'cache hits',total['hits'],'computed',total['misses'],'slot replacements',total['collisions'])
    for j in '01':
        print('det',1 if j=='0' else -1,*[k+'='+str(total[k+j]) for k in ['ok','extras','failed','maximum','reused','checks']])
    return total
def main():
    ex=coverage()
    a=summary(here/'results',8191,ex)
    b=summary(here/'second',10007,ex)
    for k in ['regular','seen','ok0','ok1','extras0','extras1']:assert a[k]==b[k]
    stride=set(range(0,N,100000))
    joint=[(i,j,r) for (i,j),R in ex.items() for r in R&stride]
    assert len(joint)==1
    print('one stride slot requires a new frame',joint[0])
    ct=0
    with tarfile.open(log/'ex12_certificates_sample.tar.xz','r:xz') as tar:
        for member in tar:
            i,j=map(int,re.findall(r'\d+',member.name))
            positions=ex[i,j] if member.name.startswith('fallback_') else stride-ex[i,j]
            got=[lex(list(map(int,line.split(b' | ')[0 if member.name.startswith('fallback_') else 1].split()))) for line in tar.extractfile(member)]
            assert got==sorted(positions)[:100]
            ct+=len(got)
    assert ct==12000
    print('PASS exact first 100 positions, 120 files; predicted stride-only, fallback, union',23999,126784,150783)
    if len(sys.argv)>1:
        for f in sys.argv[1:]:
            assert b''.join(sorted(s for i in range(5) for s in (Path(f)/f'{i}.txt').read_bytes().splitlines(keepends=True)))==read_exceptions()
if __name__=='__main__':main()
