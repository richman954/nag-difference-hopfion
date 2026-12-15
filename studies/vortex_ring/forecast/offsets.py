"""Run in offset/ using the exact primary functions and an alternative design."""
from pathlib import Path
import os,sys
import setup
import numpy as np
base=Path(__file__).resolve().parent
root=base/'offset'
setup.P=root
setup.data=root/'raw'
for x in ('raw','tables','logs'):(root/x).mkdir(exist_ok=True,parents=True)
setup.blocks=['X3','X5']
for b,s in [('X3',1.15),('X5',-1.8)]:
    q=setup.designs['R'+b[1]].copy()
    a=np.deg2rad(q['angle'])
    q['x']-=s*np.sin(a)
    q['y']+=s*np.cos(a)
    setup.designs[b]=q
import forecast,drive,extract,extend,score,verify,confirm
def prepare():
    for b in setup.blocks:setup.pre(b)
def predict():
    rows,maps=forecast.allrows()
    setup.write(root/'tables/forecasts.csv',rows);setup.write(root/'tables/risk.csv',maps)
def late():
    for b in setup.blocks:
        for a in 'UP':
            c=b+a
            if not (setup.data/(c+'_done')).exists():
                drive.solve(c);extract.extract(c)
def follow():
    if list(extend.eligible()):
        extend.compile_long()
        for c in extend.eligible():
            if not (setup.data/(c+'_extra.npz')).exists():extend.rerun(c)
def check():
    t=score.run()
    for b in setup.blocks:verify.check_labels(b)
    rows=[]
    for r in t['branches']:
        c=r['code'];d=confirm.classify(setup.read(setup.data/(c+'_trace.csv')))
        assert d['verdict']==r['verdict']
        rows.append(dict(code=c,**d))
        print(c,'full check frames',verify.check_snapshots(c))
    setup.write(root/'tables/confirmation.csv',rows)
    extend.replay()
if __name__=='__main__':
    for a in sys.argv[1:]:
        {'prepare':prepare,'predict':predict,'late':late,'follow':follow,'check':check}[a]()
