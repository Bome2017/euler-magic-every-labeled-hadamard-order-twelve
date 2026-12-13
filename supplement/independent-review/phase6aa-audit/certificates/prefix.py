"""Bound the original ex12flag.c at 10,001 permutations per job. All modifications are in a temporary source copy."""
from pathlib import Path
import sys, tempfile, concurrent.futures, os, shutil, subprocess
sys.path.insert(0,str(Path(__file__).resolve().parent))
import check as v
if not __debug__:raise RuntimeError('Enable assertions')
limit=10001
probes=r"""
    if(P[0]!=f0)return 90;
    {
        unsigned seen=1u<<f0;
        long long order=0;
        for(int a=1;a<12;++a){
            if(P[a]<0||P[a]>=12||(seen&(1u<<P[a])))return 91;
            int digit=0;
            for(int b=0;b<P[a];++b)if(!(seen&(1u<<b)))++digit;
            order=order*(12-a)+digit;
            seen|=1u<<P[a];
        }
        if(order+1!=cnt||seen!=4095u)return 92;
    }
"""
def main():
    data=v.load_sample()
    v.coverage()
    full={}
    for line in (v.log/'ex12flag.log').read_text().splitlines():
        i,j,row=v.counts_of(line)
        full[i,j]=row
    c=v.src/'scripts/A30/ex12flag.c'
    assert v.marker(c)=='c514d0c870d7e0ae010196b4a4977c8284f645af002ee10224a3207c4adf20df'
    source=c.read_text()
    key='    cnt++;'
    end='    // next permutation of P[1..11]'
    assert source.count(key)==source.count(end)==1
    source=source.replace(key,key+probes).replace(end,f'    if(cnt=={limit})break;\n'+end)
    workers=int(os.environ.get('JOBS',2))
    assert 1<=workers<=2
    with tempfile.TemporaryDirectory() as dir_:
        temp=Path(dir_)
        for f in ['h12.txt','sig.txt']:shutil.copyfile(v.base/f,temp/f)
        src=temp/'bounded.c';src.write_text(source)
        exe=temp/'bounded'
        subprocess.run([os.environ.get('CC','cc'),'-std=c11','-O3','-fsanitize=undefined',
                        '-fno-sanitize-recover=all',src,'-o',exe],check=True)
        env=dict(os.environ,UBSAN_OPTIONS='halt_on_error=1')
        def job(key):
            i,j=key
            out=subprocess.check_output(['nice','-n','10',exe,str(i),str(j),str(v.stride)],
                                        cwd=temp,text=True,env=env)
            assert len(out.splitlines())==1
            a,b,row=v.counts_of(out.rstrip('\n'))
            f,total,nr,first,retry,fail,*stages=row
            assert (a,b)==key and total==first+retry==limit and nr==fail==0
            assert f<=retry<=sum(stages) and all(x<=y for x,y in zip(row,full[key],strict=True))
            assert (temp/f'fail_s{i}_f{j}.txt').read_bytes()==b''
            groups=[];matched=[]
            for fb in (0,1):
                name=v.name(i,j,fb)
                got=(temp/name).read_bytes().splitlines(keepends=True)
                old=data[name].splitlines(keepends=True)
                slots=[v.parse(t,i,j,fb)[0] for t in got]
                assert sorted(set(slots))==slots and all(z<limit for z in slots)
                assert got[:100]==old[:len(got)]
                if len(got)<100:assert v.parse(old[len(got)],i,j,fb)[0]>=limit
                groups.append(set(slots));matched.append(min(100,len(slots)))
            cert,fallback=groups
            assert len(fallback)==f and cert==set(range(0,limit,v.stride))-fallback
            return row,len(cert),matched
        rows=[];ident=nmi=nmf=0
        with concurrent.futures.ThreadPoolExecutor(workers) as pool:
            for (i,j),(row,k,m) in zip(v.jobs,pool.map(job,v.jobs),strict=True):
                rows.append(row);ident+=k;nmi+=m[0];nmf+=m[1]
                print('sigma',i,'first',j,'fallback,total,nonregular,firstTry,retry,fail,stages',*row)
        total=list(map(sum,zip(*rows,strict=True)))
        assert total[1]==60*limit
        print('PASS original bounded C under UBSan. Totals',*total)
        print('rows compared byte for byte: implicit identities',nmi,'of',ident,'fallback',nmf,'of',total[0])
        print('PASS every permutation at expected job rank, prefix counts agree with all 120 files')
if __name__=='__main__':main()
