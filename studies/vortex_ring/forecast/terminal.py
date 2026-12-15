"""Exploratory. Move the measurement window to the last four trackable integer
times before each confirmed reconnection. Neither forecasting nor selection
uses this window. Selection on verified events precludes binary prediction.
"""
from score import *
def run():
    pred={r['block']:r for r in read(results/'forecasts.csv')}
    rows=[]
    for r in read(results/'branches.csv'):
        if r['verdict']!='first_gap':continue
        c=r['code'];p=pred[c[:2]]
        z,_,_,_=history(c)
        stop=len(z)-1
        assert 0<float(r['event'])-stop<=2 and stop>100 and r['closest_label']!=''
        prep=z[46:49].mean(0)
        loss=np.trapezoid(np.maximum(prep-z[-4:],0.),axis=0)
        assert loss.sum()>0
        start=int(np.argmax(windows(loss)))
        closest=int(r['closest_label'])
        a=dict(code=c,first_join=r['event'],begin=stop-3,end=stop,peak=start,
            closest=closest,peak_includes_closest=int(closest in idx[start]),
            displacement_since_100=distance(r['observed'],start))
        for k in ['combined','initial','weak','angle_lookup','near','observed']:
            q=int(r[k] if k=='observed' else p[k])
            a.update({k+'_hit':int(distance(start,q)<=15),k+'_covers_contact':int(closest in idx[q])})
        rows.append(a)
    write(results/'terminal.csv',rows)
    print('Exploratory pre-join windows',len(rows))
if __name__=='__main__':run()
