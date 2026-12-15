"""Independent checks of scheduling, permutation controls and saved measurement consistency."""
from compare import *
from outcomes import endpoint, locate, ticks
from simulate import sha
import sys
def checks(quick=False):
    for line in (P/'protocol.sha256').read_text().splitlines():
        expected,src=line.split()
        assert sha(P/src)==expected,src
    names=[r['case'] for r in designs()]
    fam=np.array([s[:4] for s in names]); sector=np.array([int(s[1]) for s in names])
    assert len(set(fam))==32 and len(set(names))==40
    records=[]
    for name in names:
        with np.load(R/(name+'_early.npz')) as d:
            data=dict(d)
            f=extract(data)
            data['logj'][:-1]*=-2
            for before,after in zip(f[:4],extract(data)[:4]):np.testing.assert_array_equal(before,after)
            data['t'][-1]=49
            try:extract(data)
            except AssertionError:pass
            else:raise ValueError('future row accepted')
            records.append(f)
    blocks=tuple(np.stack(v) for v in zip(*records))
    X=models(blocks)['D']
    near=blocks[0][:,:,0].argmin(1)
    assert set(((near+15+30)%240)//60)==set(range(4))
    z=blocks[-1]
    d=np.diff(z,axis=1)
    for rep in range(4):
        inc=shuffle(z,fam,rep,'increments')
        np.testing.assert_array_equal(np.sort(inc,axis=1),np.sort(d,axis=1))
        for fn in (lambda x:x,abs):
            np.testing.assert_allclose(fn(d).sum(1),fn(inc).sum(1),atol=1e-13)
        sh=shuffle(z,fam,rep,'levels')
        rebuild=z[:,:1]+np.cumsum(sh,axis=1)
        np.testing.assert_allclose(np.sort(rebuild,axis=1),np.sort(z[:,1:],axis=1),atol=1e-13)
        np.testing.assert_allclose(rebuild[:,-1],z[:,-1],atol=1.e-13)
    print('PASS protocol, labels, cutoff, earlier measurements isolated, both shuffles')
    if quick:
        y=np.column_stack([np.arange(40)*5,np.arange(40)%2]).astype(float)
    else:
        info,features,fam,sector,fine,y,y140=load_data()
        X=models(features)['D']
        near=features[0][:,:,0].argmin(1)
    if quick:fine=np.zeros(len(y),bool)
    forecasts=predict(X,near,y,fam,sector,fine)
    for s in range(4):
        altered=y.copy()
        altered[sector==s]=np.nan
        other=predict(X,near,altered,fam,sector,fine)
        np.testing.assert_array_equal(other[sector==s],forecasts[sector==s])
    moved=y.copy();moved[:,0]=(moved[:,0]+43)%240
    shifted=predict(np.roll(X,43,axis=1),(near+43)%240,moved,fam,sector,fine)
    np.testing.assert_array_equal(shifted[:,0],(forecasts[:,0]+43)%240)
    np.testing.assert_allclose(shifted[:,1],forecasts[:,1],atol=1e-11)
    print('PASS masked hold-out targets and 43-label rotation')
    if quick:return
    for code in codes()+['S0P3x','S1P3x']:
        trace=read(R/(code+'_trace.csv'))
        assert len(trace)==len(ticks)==540
        r=read(R/(code+'_result.csv'))[0]
        assert r['case']==code
        a=endpoint(trace[:340],140);b=endpoint(trace,180)
        assert a['verdict']==r['primary'] and b['verdict']==r['through180']
        assert r['outcome']==(a['verdict'] if a['verdict']!='unresolved' else b['verdict'])
        if r['late']:
            assert int(r['late'])==locate(np.load(R/(code+'_late.npy')))
            assert all(int(u['agree'])==int(u['nloops'])==int(u['nopen'])==1 for u in trace if float(u['t'])<=100)
        assert float(r['max_energy_drift'])<1.e-3
    print('PASS two decision checks on all 46 traces, both horizons, energy and location targets')
    check=read(R/'restart.csv')
    assert len(check)==352 and all(row['continuous']==row['restarted'] for row in check)
    print('PASS continuous vs. t=48 checkpoint restart, 352 sampled output files')
if __name__=='__main__':checks('--quick' in sys.argv)
