"""Clock-label negative control. Replay identical initial fields for 68 units each.
The only temporary change to the solver is enabling its final-state dump for longer runs.
"""
from branch import *
import shutil
def run():
    name='P2a';orig='P2a_112n';cfg=design()[2]
    assert cfg['case']==name
    source=W/name/'at112.bin'
    d=next(v for v in read(R/'main_design.csv') if v['key']==orig)
    assert sha(source)==d['source']
    predictions=predict([dict(d,t=t) for t in [96,112]])
    write(R/'clock_scores.csv',predictions)
    see=(P/'solver/gp.cpp').read_text()
    assert see.count('if(end<=56)')==1
    folder=W/'timer';folder.mkdir(exist_ok=True)
    (folder/'gp.cpp').write_text(see.replace('if(end<=56)','if(true)'))
    sp.run(['g++','-O3','-ffast-math','-march=native','-mprefer-vector-width=512','-fopenmp','-std=c++17','-DYSPAN=80',folder/'gp.cpp','-o',folder/'gp'],check=True)
    old=launch.__globals__['W'];launch.__globals__['W']=folder
    results=[]
    for kind in ['free','pulse']:
        original=read(R/((name if kind=='free' else orig)+'_trace.csv'))
        base=next(j for j,o in enumerate(original) if float(o['t'])==112)
        for start in [96,112]:
            dest=folder/(kind+str(start));dest.mkdir(exist_ok=True)
            if kind=='free':shutil.copyfile(source,dest/'state.bin')
            else:pulse(source,dest,H,[float(d[k]) for k in 'xyz'],7.5,35,-1)
            before=sha(dest/'state.bin')
            launch(cfg,dest,start,start+68,H)
            after=sha(dest/'state.bin')
            q=original[:base+1]
            for j in range(1,341):
                obs=topcheck.measure(dest/f'{start*10+2*j:05d}.bin',H)
                obs['t']=112+j/5
                q.append(obs)
            assert summary(q)['time']==summary(original)['time']
            same_count=sum(all(str(z[k])==str(ref[k]) for k in z if k!='t') for z,ref in zip(q[base+1:],original[base+1:],strict=True))
            result=dict(arm=kind,clock=start,elapsed=68,initial=before,final=after,match_rows=same_count,
                        verified_join_lag=round(float(summary(q)['time'])-112,6))
            results.append(result);print(result,flush=True)
            for f in dest.glob('*.bin'):f.unlink()
        assert results[-1]['initial']==results[-2]['initial'] and results[-1]['final']==results[-2]['final']
    launch.__globals__['W']=old
    write(R/'relabel.csv',results)
if __name__=='__main__':run()
