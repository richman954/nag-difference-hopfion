"""Reconstruct both the old phase-pair screen and the new 16-run development screen."""
from pathlib import Path
from itertools import combinations
import numpy as np
import prep as p,arc,tracking,screen,tracked
from measure import S,load,metrics,window,dot,norm,eg
from recover import H,record
from prepare import raw,arms,local,current
R=Path('results');R.mkdir(exist_ok=True)
mesh='ctfx'
def mean(z,k,idx):return z[k][idx].mean()
def moving(z):
    row,_=arc.summarize(z['x'],z['line'],np.vstack([z['rv'],z['linev']]),z['J'],z['s2'],z['A'])
    assert row['start']==z['start']
    idx=window(row['start'])
    zz=metrics(z['D'],z['node_dr'],z['rel'])
    for k in ('align','q','align_v','fraction','gap_rel'):
        row[k]=mean(z,k,idx)
    row.update(node_align=mean(zz,'align',idx),residual_max=z['residual'][idx].max(),
               radial_rms=np.sqrt(np.mean(z['radial'][idx]**2)),mean_shell_energy=mean(z,'shell_energy',idx))
    return row
def angle(a,b):return np.degrees(np.arccos(np.clip(abs(dot(a,b)),0,1)))
def screen_points(seq):
    def project(z):return z['e']*(norm(z['dr'])*z['fraction'])[:,None]
    def gap(z):return np.minimum(z['s2']**2,z['s1']**2-z['s2']**2)
    def worst(fun):return np.maximum.reduce([fun(a,b) for a,b in combinations(seq,2)])
    err=worst(lambda a,b:np.linalg.norm(a['G']-b['G'],ord=2,axis=(1,2)))
    pos=worst(lambda a,b:norm(a['x']-b['x']))
    de=worst(lambda a,b:norm(project(a)-project(b)))
    theta=worst(lambda a,b:angle(a['weak'],b['weak']))
    gap0=np.minimum.reduce([gap(a) for a in seq])
    proj=np.minimum.reduce([norm(project(a)) for a in seq])
    good=(pos<=min(H[a['mesh']] for a in seq)/2)&(theta<=10)&(gap0>2*err)&(proj>2*de)
    out=dict(delta_G=err,delta_x=pos,axis_angle=theta,delta_projected=de,min_gap=gap0,
             gap_ratio=gap0/np.maximum(err,1e-16),min_proj=proj,eligible=good)
    for k in ('align','q','J','A'):
        out['delta_'+k]=worst(lambda a,b:abs(a[k]-b[k]))
    return out
def subset(z,ids,m):return dict(mesh=m,**{k:z[k][ids] for k in ('x','G','dr','fraction','s1','s2','weak','e','align','q','A','J')})
def original():
    data={};rows=[];cross=[];pairs=[]
    for r in p.read(p.R/'features.csv'):
        name=r['case'];m=name[-1]
        for t,stem in [(88,name[:2]+m),(104,name)]:
            if stem in data:continue
            z=load(stem+'_'+str(t));assert str(z['digest'])==r['at'+str(t)]
            a=moving(z);data[stem]=(z,a)
            rows.append(dict(case=stem,mesh=m,t=t,**a))
    for name,(z,a) in data.items():
        if 'p' in name:
            b=data[name.replace('p','m')][1]
            pairs.append(dict(family=name[:2],mesh=name[-1],plus=a['align'],minus=b['align'],
                   contrast=a['align']-b['align'],velocity_contrast=a['align_v']-b['align_v']))
        if name[-1]=='c':
            y,b=data[name[:-1]+'f']
            ids=window(a['start'])
            # Compare the same stored knot numbers, flag disagreement in spatial registration.
            w=screen_points([subset(z,ids,'c'),subset(y,ids,'f')])
            for j,k in enumerate(ids):
                cross.append(dict(case=name[:-1],label=k,t=(88 if len(name)==3 else 104),
                        start_c=a['start'],start_f=b['start'],**{l:x[j] for l,x in w.items()}))
    p.write(R/'original_arcs.csv',rows);p.write(R/'original_contrasts.csv',pairs);p.write(R/'original_resolution.csv',cross)
def series(arm,m):
    old=arm in ['plus','minus']
    name='N1'+arm[0]+'0'+m if old else 'P'+arm+m
    base=load('N1'+m+'_88')
    after=load(name+('_kick' if old else '_88'))
    timeline=[88,92,96,100,104]
    later=[load(name+'_'+str(t)) for t in timeline[1:]]
    ref=load('N1c_88')
    idx=window(int(ref['start']));assert np.array_equal(idx,window(int(base['start'])))
    frames=[ref,base,after]+later
    # Start each setting from a normal projection of the primary reference.
    # The scalar restoration gate below uses the original within-grid convention.
    coords=np.stack([z['x'] for z in frames])
    q=tracking.track(coords,0)[:,idx]
    projected={k:tracking.sample(np.stack([z[k] for z in frames]),q) for k in ['x','D','dr','rel','rv']}
    # Preserve archived within-grid gate, evaluated on the pre-perturbation grid.
    original=[base]+later
    q0=tracking.track(np.stack([z['x'] for z in original]),0)[:,idx]
    logs=tracking.sample(np.log(np.stack([np.column_stack([z[k] for k in ['J','s2','A']]) for z in original])),q0)
    dd=tracked._differences(logs);ff=tracked._flags(dd,.005)
    restoration=[]
    for j,label in enumerate(idx):
        restoration.append(dict(arm=arm,mesh=m,label=label,center=int(j==15),**{k:v[j] for k,v in dd.items()},
                                **{k:int(v[j]) for k,v in ff.items()}))
    out={};rows=[]
    for i,t in enumerate(['pre',*timeline],1):
        z=frames[i];mv=moving(z);v={k:a[i] for k,a in projected.items()}
        v.update(metrics(v['D'],v['dr'],v['rel']));v.update(mesh=m)
        out[t]=v
        x=dict(arm=arm,mesh=m,t=t,label=idx[15],center_knot=q[i,15],center_speed=norm(v['rv'])[15])
        for k in ['align','align_v','q','J','A','s1','s2','gap_rel']:
            x['center_'+k]=v[k][15];x['tracked_'+k]=v[k].mean()
        rows.append(dict(**x,**{'moving_'+k:y for k,y in mv.items()}))
    return out,rows,restoration
def check_sources():
    rows=[]
    for path in sorted(S.glob('*.npz')):
        n=path.stem;z=load(n)
        m,t=n.split('_');g=m[-1]
        if m.startswith('N') and len(m)>3 and t!='kick':
            assert str(z['digest'])==next(r['source'] for r in record(m) if int(r['t'])==int(t))
        val,grad=eg.interp(z['w'].reshape(-1,4,4,4),z['u'],float(z['h']))
        np.testing.assert_allclose(z['D'],np.stack([grad.real,grad.imag],1),atol=1e-12)
        zz=metrics(z['D'],z['dr'],z['rel'])
        for key in zz:np.testing.assert_allclose(z[key],zz[key],atol=1e-11)
        assert np.max(abs(val))<1e-7
        rows.append(dict(sample=n,h=float(z['h']),dt=float(z['dt']),sha256=str(z['digest']),max_residual=max(abs(val))))
    assert len(rows)==160
    p.write(R/'field_sources.csv',rows)
def summarize():
    preps=[];energy=[];series_rows=[];gates=[];coords={};cross=[];match=[];diff=[]
    for arm in ['plus','minus']+arms:
        for m in mesh:
            if arm in arms:
                name='P'+arm+m;info=p.read(raw/(name+'_prep.csv'))[0]
                assert info['prepared']==str(load(name+'_88')['digest'])
                with np.load(raw/(name+'.npz')) as z:
                    a,b=z['old'],z['changed'];h=float(z['h'])
                    assert abs(local(b,h)-local(a,h)-float(info['work']))<1e-8
                    assert abs(((abs(b)**2-abs(a)**2).sum()*h**3)-float(info['dm']))<1e-10
                    np.testing.assert_allclose(current(a,b,h,z['w']),[float(info[k]) for k in ('current_core','current_active')])
                    np.testing.assert_array_equal(a[z['w']==0],b[z['w']==0])
                    mt=metrics(z['D'],z['dr'][None],z['initial_rel'][None])
                    for k in ['align','J','A','q']:np.testing.assert_allclose(mt[k][0],float(info[k]),atol=1e-12)
                top=p.read(raw/(name+'_top.csv'))
                assert len(top)==(80 if m=='c' else 160)
                u=[z['t'] for z in top if z['classification']!='separate']
                info.update(samples=len(top),unknown=sum(r['classification']=='unknown' for r in top),
                            joined=sum(r['classification']=='joined' for r in top),unverified_times=' '.join(u))
                preps.append(info)
                for r in p.read(raw/(name+'_energy.csv')):
                    energy.append(dict(arm=arm,mesh=m,**r,drift=float(r['energy'])-float(info['work'])-float(info['energy0'])))
            v,rows,rr=series(arm,m);coords[arm,m]=v;series_rows.extend(rows);gates.extend(rr)
        for t in coords[arm,'c']:
            stats=screen_points([coords[arm,g][t] for g in mesh])
            for j,k in enumerate(window(234)):
                cross.append(dict(arm=arm,t=t,label=k,center=int(j==15),**{l:a[j] for l,a in stats.items()}))
    for a,b in [('plus','minus'),('parallel','transverse'),('parallel','magnitude')]:
        for t in coords[a,'c']:
            ca={m:coords[a,m][t] for m in mesh};cb={m:coords[b,m][t] for m in mesh}
            for view in ['center','tracked','moving']:
                def values(x):return np.array([r[view+'_align'] for r in series_rows if r['arm']==x and r['t']==t])
                va,vb=values(a),values(b)
                shifts=max(np.ptp(va),np.ptp(vb));z=va-vb
                diff.append(dict(first=a,second=b,t=t,scope=view,**dict(zip(["contrast_"+g for g in mesh],z)),
                    drift=shifts,meets_contrast=int(min(abs(z))>=.25 and min(abs(z))>shifts and min(z)*max(z)>0)))
            for m in mesh:
                def get(k):return {j[7:]:v for r in series_rows if r['arm']==k and r['mesh']==m and r['t']==t for j,v in r.items() if j.startswith('moving_')}
                d=screen.match(get(a),get(b))
                ca0,cb0=ca[m],cb[m]
                ui=np.log(cb0['J']/ca0['J']);vi=np.log(cb0['s2']/ca0['s2'])
                if b=='magnitude':
                    use={k:abs(d[k])/l for k,l in screen.CAL.items() if k!='logsv'}
                    d.update(limiting=max(use,key=use.get),worst=max(use.values()))
                match.append(dict(first=a,second=b,t=t,mesh=m,**d,center_dlogJ=ui[15],
                    center_dlogs2=vi[15],center_dist=norm(ca0['x']-cb0['x'])[15],
                    center_speed_difference=norm(ca0['rv']-cb0['rv'])[15],
                    axis_angle=angle(ca0['weak'],cb0['weak'])[15],reference_angle=angle(ca0['e'],cb0['e'])[15]))
    for name,rows in [('preparations',preps),('diagnostics',energy),('timeline',series_rows),
        ('restoration',gates),('resolution',cross),('match',match),('contrasts',diff)]:
        p.write(R/(name+'.csv'),rows)
if __name__=='__main__':
    original();check_sources();summarize()
