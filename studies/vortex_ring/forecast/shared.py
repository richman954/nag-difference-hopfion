"""Post hoc location comparison at the latest common pre-join integer time.
The original 97-100 eligibility decision stays unchanged.
"""
from engine import *
import score
def matched(i):
    cases=[k+i+a for k in ['R','X'] for a in 'UP']
    logs={}
    for c in cases:
        d=P/'raw' if c[0]=='R' else P/'offset/raw'
        old=score.data
        try:
            score.data=d
            z,_,g,_=score.history(c)
        finally:score.data=old
        records=read(d/(c+'_trace.csv'))
        for v in records:
            if float(v['t'])>min(len(z)-1,100):break
            assert int(v['agree'])==int(v['nloops'])==int(v['nopen'])==1
        logs[c]=z
    end=min([100]+[len(z)-1 for z in logs.values()])
    assert end>60
    result={}
    for c,z in logs.items():
        x=z[end-3:end+1]
        y=z[46:49].mean(0)-x
        w=np.trapezoid(np.maximum(y,0),axis=0)
        q=np.sum(np.abs(y)*np.array([.25,.5,.5,.25])[:,None]+y*np.array([.25,.5,.5,.25])[:,None],axis=0)
        assert np.allclose(w,q) and w.sum()>0
        p=score.windows(w)
        start=int(p.argmax())
        absolute=int(np.argmin(score.windows(np.trapezoid(x,axis=0))))
        result[c]=dict(exploratory_start=end-3,exploratory_end=end,shared_peak=start,shared_absolute=absolute,
            shared_peak_share=float(p.max()*30/w.sum()))
    for c,a in result.items():
        a['shared_shift']=score.distance(a['shared_peak'],result['R'+c[1:]]['shared_peak'])
    return result
if __name__=='__main__':print(matched('3'))
