"""Matched-energy pulses with locked predictions and separate receiver readings."""
from risks import *
from features import _core
from scipy.spatial import cKDTree
def record(r,n,t,h,panel):
    rows=read(R/(n+'_obs.csv'));v=next(z for z in rows if int(z['t'])==t)
    src=W/n/f'at{t}.bin';assert sha(src)==v['source']
    _,f=energy.load(src,h)
    q=_core(f,h)[0];x,l=q[:240],q[240:]
    g,k=cKDTree(l).query(x);j=g.argmin()
    assert abs(float(v['point_gap'])-g[j])<1.e-9
    inputs=readings(rows,t)
    for lead in OFFSETS:
        center=np.array([float(v[c]) for c in 'xyz'])+[lead,0,0]
        distance=np.linalg.norm(q-center,axis=1).min()-7.5
        receiver=x[j]
        key=n+'_'+str(t)+('n' if lead==OFFSETS[0] else 'f')
        yield dict(key=key,case=n,family=r['family'],axial0=r['axial'],theta=r['theta'],mesh=v['mesh'],panel=panel,t=t,lead=lead,
            **dict(zip(['x','y','z'],center)),**dict(zip(['rx','ry','rz'],receiver)),center_distance=np.linalg.norm(center-receiver),
            clearance=distance,source=sha(src),dx=lead-12.5,transverse=0.,**inputs)
def freeze(stage,cases):
    assert len(cases)==len({s['key'] for s in cases})
    assert min(v['clearance'] for v in cases)>=1
    assert not any((R/(v['key']+'_power.csv')).exists() for v in cases)
    assert not (R/(stage+'.lock')).exists()
    write(R/(stage+'_design.csv'),cases)
    write(R/(stage+'_forecasts.csv'),predict(cases))
    files=['base.sha256','methods.md','branch.py','risks.py','sense.py','match.py']+['raw/'+stage+'_'+z+'.csv' for z in ['design','forecasts']]
    files+=['raw/'+z+'_obs.csv' for z in sorted(set(r['case'] for r in cases))]
    if stage=='extra':files+=['raw/selected.csv','select_pairs.py']
    (R/(stage+'.lock')).write_text(''.join(sha(P/k)+'  '+k+'\n' for k in files))
    print(stage,len(cases),sha(R/(stage+'.lock')),min(v['clearance'] for v in cases),flush=True)
def lock():
    cases=[]
    for r in design():
        for t in TPS:cases.extend(record(r,r['case'],t,H,'balanced'))
    for r in design()[:2]:
        for t in [104,112]:cases.extend(record(r,r['case']+'r',t,.625,'refinement'))
    freeze('main',cases)
def verify(stage):
    for fn in (P/'base.sha256',R/(stage+'.lock')):
        for line in fn.read_text().splitlines():
            s,p=line.split('  ');assert sha(P/p)==s,p
def receiver(d,base,r,t,h):
    a=np.deg2rad(float(r['theta']))
    mid=np.rint(np.array([40,40+10*np.cos(a),40+10*np.sin(a)])/h).astype(int)
    half=np.rint(np.array([16,11,11])/h).astype(int)
    dims=2*half+1
    pos=(np.array([float(r['r'+c]) for c in 'xyz'])+[40,30,55])/h
    grid=np.mgrid[-3:4,-3:4,-3:4].reshape(3,-1).T+np.rint(pos).astype(int)
    grid=grid[np.linalg.norm(grid-pos,axis=1)*h<=1.25]
    xyz=grid-mid+half
    assert np.all((xyz>=0)&(xyz<dims)) and len(grid)>8
    idx=xyz@np.array([1,dims[0],dims[0]*dims[1]])
    def observations(path,tt):
        raw=np.fromfile(path/f'density{tt}.bin',dtype='f')
        assert raw.size==dims.prod()
        return raw[idx].astype(float)
    samples=[]
    for lag in range(17):
        delta=observations(d,t+lag)-observations(base,t+lag)
        samples.append(dict(key=r['key'],lag=lag,n=len(idx),rms=np.sqrt(np.mean(delta**2)),signed=delta.mean()))
    assert samples[0]['rms']<1.e-6
    return samples
def drive(row,r):
    key=row['key'];n=row['case'];t=int(row['t']);h=.625 if row['mesh']=='fine' else H
    src=W/n/f'at{t}.bin'; assert sha(src)==row['source']
    if (R/(key+'_outcome.csv')).exists():return
    d=W/key;d.mkdir(exist_ok=True)
    assert float(row['clearance'])>=1
    _,field=energy.load(src,h);baseline=energy.diagnostic(field,h)
    center=np.array([float(row[k]) for k in 'xyz'])
    amp=pulse(src,d,h,center,7.5,35,-1)
    _,f=energy.load(d/'state.bin',h)
    E=energy.diagnostic(f,h);assert abs(E-baseline-35)<2.e-4 and amp<0
    write(R/(key+'_power.csv'),[dict(key=key,source=sha(src),baseline=baseline,amp=amp,work=E-baseline)])
    launch(r,d,t,180,h)
    v=check(key,h,E,n,t)
    readings=receiver(d,W/n,row,t,h)
    write(R/(key+'_sensor.csv'),readings)
    write(R/(key+'_outcome.csv'),[v])
    print(key,v['outcome'],v['time'],v['disagree'],flush=True)
    release(key)
def execute(stage,subset='all'):
    verify(stage)
    configs={d['case']:d for d in design()}
    if stage=='extra':
        from select_pairs import chosen_configs
        configs.update({d['case']:d for d in chosen_configs()})
    for r,p in zip(read(R/(stage+'_design.csv')),read(R/(stage+'_forecasts.csv')),strict=True):
        assert r['key']==p['key'] and r['source']==p['source']
        if subset not in ['all',r['panel']]:continue
        drive(r,configs[r['case'].rstrip('r')])
if __name__=='__main__':
    if sys.argv[1]=='lock':lock()
    else:execute(*sys.argv[1:])
