"""Forensic check only on the first logged conjugator, no matrix testing."""
from pathlib import Path
import random,json,csv
if not __debug__:raise SystemExit("enable assertions")
inputs=Path(__file__).resolve().parents[1]/'inputs'
with (inputs/'previous/rows.tsv').open() as f:
    r1,r2,*_=csv.DictReader(f,delimiter='\t')
assert [(r['source_line'],r['delta_zero']) for r in (r1,r2)]==[('692','0'),('695','1')]
z=json.loads((inputs/'logs/A34/hunt2B.log').read_text().splitlines()[1])
assert z['row']==694
target=[next((j,row[i]) for j,row in enumerate(z['C']) if row[i]) for i in range(12)]
def prefix(seed):
    # Prefix hypothesis: one parameter pair at line 692 and three at line 695,
    # then one pair per intervening placement. This only suggests candidates.
    p=1000003;rs=random.Random(seed)
    for _ in range(8):rs.randrange(1,p)
    for slot in range(12):
        a=list(range(4));b=list(range(4,12))
        rs.shuffle(a);rs.shuffle(b)
        if [(j,rs.choice([1,p-1])) for j in a+b]==target:yield slot
        rs.randrange(1,p);rs.randrange(1,p)
found=[(seed,j) for seed in range(101) for j in prefix(seed)]
assert found==[(51,8)]
print('first logged row 694, prefix reconstruction suggests (seed,slot)',found)
print('authoritative test is complete byte equality with the pinned output')
