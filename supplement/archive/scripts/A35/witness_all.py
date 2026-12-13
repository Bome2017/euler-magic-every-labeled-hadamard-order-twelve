# Runs the exact Proposition 36.5 witness on every noncompressed frame with 0/10 successes in the given replay files.
import sys,json,subprocess
for fn in sys.argv[1:]:
    for l in list(open(fn))[1:]:
        x=json.loads(l)
        if x['direct']==0:
            out=subprocess.run([sys.executable,'/home/user/tc/A35/witness.py',json.dumps(x)],capture_output=True,text=True).stdout.strip()
            print(fn, out, flush=True)
