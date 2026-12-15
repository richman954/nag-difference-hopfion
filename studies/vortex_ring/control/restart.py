"""Supplementary zero-work restart at t=96 on the first development case."""
from intervene import *
import shutil
def validate():
    r=enrolled('dev')[0];n=r['case'];start=96
    src=W/n/'at96.bin'
    d=W/'restart';d.mkdir(exist_ok=True)
    shutil.copyfile(src,d/'state.bin')
    launch(params(r),d,start,180,H)
    rows=read(R/(n+'_trace.csv'));tests=[]
    for row,t in zip(rows,ticks,strict=True):
        if t<=start*10:continue
        observed=topcheck.measure(d/f'{t:05d}.bin',H)
        assert row=={k:str(v) for k,v in observed.items()}
        tests.append(row)
    write(R/'zero_work.csv',[dict(parent=n,t=start,digest=sha(src),frames=len(tests),last=tests[-1]['t'],equal=1)])
    thin('restart')
    print('PASS zero-work continuation reproduced',len(tests),'unforced measurements after time 96')
if __name__=='__main__':validate()
