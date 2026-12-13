# Aggregate ex12s.log: per sigma orbit, minimum number of good coordinate 4-sets over all reduced labelings, the number
# with no good sigma-invariant 4-set, and the overall fractions weighted by orbit size (uniform over labelings).
import json, collections, sys
sizes=json.load(open('sigma_reps.json'))['sizes']; stat=collections.defaultdict(lambda:[0,999,0,collections.Counter()])
for line in open('ex12s.log'):
    if not line.startswith('STAT'): continue
    w=line.split(); s=int(w[2]); st=stat[s]
    st[0]+=int(w[6]); st[1]=min(st[1],int(w[8])); st[2]+=int(w[10])
    for kv in w[12:]:
        g,c=kv.split(':'); st[3][int(g)]+=int(c)
jobs=sum(1 for l in open('ex12s.log') if l.startswith('STAT')); print('jobs complete:',jobs,'of 60')
fr_noinv=0; fr_mean=0
for s in sorted(stat):
    n,mn,ni,h=stat[s]; mean=sum(g*c for g,c in h.items())/n
    print('sigma orbit %d (size %d): labelings %d, min good 4-sets %d, mean %.1f, no good sigma-invariant 4-set %d (%.4f%%)'%(s,sizes[s],n,mn,mean,ni,100*ni/n))
    fr_noinv+=sizes[s]*ni/n; fr_mean+=sizes[s]*mean
    low=sorted(h.items())[:5]; print('   lowest counts (good 4-sets: labelings):',low)
if len(stat)==5:
    print('uniform over all labelings: no good sigma-invariant 4-set %.4f%%; mean good 4-sets %.1f of 495'%(100*fr_noinv/10395,fr_mean/10395))
    print('overall minimum number of good coordinate 4-sets:',min(v[1] for v in stat.values()))
