"""Secondary numerical controls, excluded from model selection and scoring."""
from simulate import *
from observe import early
from outcomes import one
def extra_refine():
    # Two distinct reconnection times selected only as numerical stress tests.
    for n in ['S0P3','S1P3']:
        r=next(v for v in designs() if v['case']==n)
        code=n+'x'; d=W/code; h=.625
        if (R/(code+'_result.csv')).exists():continue
        launch(r,d,0,48,h)
        (d/'early.done').write_text(sha(d/'state.bin'))
        early(code,h)
        launch(r,d,48,180,h)
        (d/'late.done').write_text(sha(d/'state.bin'))
        one(code,h)
def restart():
    n='S0P3'
    r=next(v for v in designs() if v['case']==n)
    d=W/'continuous'
    launch(r,d,0,140)
    rows=[]
    for src in sorted(d.glob('0*.bin')):
        t=int(src.stem)
        if t<=480:continue
        a=sha(src)
        b=sha(W/n/src.name)
        rows.append(dict(case=n,t=t/10,continuous=a,restarted=b))
    assert len(rows)==352 and all(x['continuous']==x['restarted'] for x in rows)
    write(R/'restart.csv',rows)
if __name__=='__main__':
    restart()
    extra_refine()
