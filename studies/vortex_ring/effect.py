"""Exploratory response after pre-specified delivery measurements. No training."""
from trials import *
from currents import net
import topcheck, motion

def join(c):
    z=get(c,'flow')
    r=get(c,'release')
    # Release reprojects independently at the seam and restarts from saved labels.
    ids=(metadata(c)['arcs']['N']+np.arange(30))%240
    data={}
    for key,first,second in [
        ('logJ',z['J'][:,ids].mean(1),r['logJ'][:,1]),
        ('moving',net(z,'moving',1,3),r['moving'][:,1]),
        ('common',net(z,'common',1,3),r['common'][:,1]),
        ('t',z['t'],r['t'])]:
        assert abs(first[-1]-second[0])<1e-7,(key,first[-1],second[0])
        data[key]=np.r_[first,second[1:]]
    assert np.allclose(data['t'],np.arange(240,341)/5)
    return data

def area(t,y):
    return float(np.trapezoid(y,t))

def run(b):
    a=get(b,'early')
    ref=tracking.sample(np.log(a['J'][46:49]),tracking.track(a['xyz'][46:49],2)).mean(0)
    base=join(b+'U')
    t=base['t']
    rows=[];series=[];comparisons=[]
    for k in 'UTA':
        c=b+k;m=metadata(c);v=join(c)
        assert m['state48']==metadata(b)['state48']
        if k=='U':assert m['state60']==metadata(b)['state60']
        else:
            assert min(x['zero_guard'] for x in m['events'])>4
            assert abs(m['added']-3.526)<1e-7
        ids=(m['arcs']['N']+np.arange(30))%240
        a0=ref[ids].mean()
        other=np.ones(240,bool);other[ids]=False
        current=get(c,'flow')['J']
        burden=(ref-current).clip(0)
        ctrl=(ref-get(b+'U','flow')['J']).clip(0)
        change=100*np.expm1(v['logJ']-base['logJ'])
        response=100*np.expm1(v['logJ']-a0)
        deficit=(a0-v['logJ']).clip(0)
        later=topcheck.replay(raw/((b if k=='U' else c)+'_trace.csv'),c)
        match=motion.match(a,get(c,'early'))
        assert match['prefix_ok']
        comparisons.append(dict(code=c,against=b+'U',**match))
        row=dict(code=c,energy=m['added'],paired_energy_error=m['energy60']-metadata(b)['energy60']-m['added'],
                 verdict=later['verdict'],first_gap=later['t_first'],rebound=later['rebound'],
                 motion_ok=match['motion_ok'],full_motion=match['full_motion'],J55_change=change[35],J60_change=change[60],
                 J68_change=change[-1],J60_vs_baseline=response[60],J68_vs_baseline=response[-1],
                 deficit60=area(t[:61],deficit[:61]),deficit68=area(t,deficit),
                 other_deficit_change=area(t[:61],(burden-ctrl)[:,other].mean(1)),
                 ring_deficit_change=area(t[:61],(burden-ctrl).mean(1)))
        for mode in ('moving','common'):
            y=v[mode];extra=y-base[mode]
            for label,span in [('pre',slice(0,61)),('after',slice(60,None)),('full',slice(None))]:
                row[mode+'_'+label]=area(t[span],y[span])
                row[mode+'_'+label+'_extra']=area(t[span],extra[span])
                row[mode+'_'+label+'_unsigned']=area(t[span],np.abs(y[span]))
        rows.append(row)
        for j,tt in enumerate(t):
            series.append(dict(code=c,t=tt,moving=v['moving'][j],common=v['common'][j],
                               J_change=change[j],J_vs_baseline=response[j]))
        print(c,later['verdict'],later['t_first'],'J vs U at 55,60,68',change[[35,60,-1]],
              'deficit',row['deficit68'],'ring diff',row['ring_deficit_change'],'motion',row['motion_ok'])
    comparisons.append(dict(code=b+'T',against=b+'A',**motion.match(get(b+'A','early'),get(b+'T','early'))))
    return rows,series,comparisons

if __name__=='__main__':
    results=[run(b) for b in ['G63','G59']]
    for name,rows in zip(('response','series','motion'),zip(*results)):
        write(out/(name+'.csv'),sum(rows,[]))
