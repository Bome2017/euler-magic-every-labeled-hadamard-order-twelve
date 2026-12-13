# Write (or, with --check, compare against) the exact integer matrices F0, FD, FA at the recovered frame.
import os, sys, json
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','lib'))
import hadfam as hf
H,sigs=hf.load_inputs(); row=json.load(open(os.path.join(hf.INPUTS,'row73493.json')))
F=hf.forms_Q(hf.labeled(H,row['Pm']),sigs[row['s']],row['C'])
data={'row':row['row'],'sigma_index':row['s'],'F0':[[int(x) for x in F[0].row(i)] for i in range(12)],
      'FD':[[int(x) for x in F[1].row(i)] for i in range(12)],'FA':[[int(x) for x in F[2].row(i)] for i in range(12)]}
out=os.path.join(os.path.dirname(os.path.abspath(__file__)),'frame_forms.json')
if '--check' in sys.argv:
    ok=json.load(open(out))==data; print('frame_forms.json matches recomputation:',ok); sys.exit(0 if ok else 1)
json.dump(data,open(out,'w'),indent=1); print('wrote',out)
