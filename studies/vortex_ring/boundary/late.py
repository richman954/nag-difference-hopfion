"""Additional snapshots for suspected late wall contacts. Added after primary runs."""
from simulate import *
from topology import _vertices,geometry,state
import topcheck as tc
import time
def last(v,d,trace):
    n=v['name'];tc.ORIGIN=Z0-v['pad'];tc.BOX=80+2*v['pad']+np.array([v['extra'],0,0])
    times=[i for i,r in enumerate(trace) if float(r['t'])>=270 and state(r)==1]
    if not times:return
    i=times[-1];row=trace[i]
    p=d/f"{round(10*float(row['t'])):05d}.bin"
    g=_vertices(p,v['h'],{k:float(row[k]) for k in ['gap','length','wall','open_length']})
    x=g['ring'];m=np.r_[x.min(0)-tc.ORIGIN,tc.ORIGIN+tc.BOX-x.max(0)]
    assert abs(m.min()-float(row['wall']))<1e-8
    data=dict(case=n,t=row['t'],face=['-x','-y','-z','+x','+y','+z'][m.argmin()],gap=row['gap'],wall=m.min(),length=g['length'],**dict(zip(['xmin','ymin','zmin','xmax','ymax','zmax'],m)))
    write(R/(n+'_lateface.csv'),[data])
    write(R/(n+'_latevertices.csv'),[dict(case=n,i=k,x=a,y=b,z=c) for k,(a,b,c) in enumerate(x)])
    print(n,data['face'],data['t'],data['wall'],flush=True)
def picked(v):return v['grid']=='f' or v['pad']>0
if __name__=='__main__':
    for v in design():
        if not picked(v):continue
        n=v['name'];d=W/n;tmp=W/'preserve'/n
        tmp.mkdir(parents=True,exist_ok=True)
        while not (d/'ready').exists():time.sleep(.25)
        for f in d.glob('0[23]*.bin'):
            if int(f.stem)>=2700:shutil.copyfile(f,tmp/f.name)
        while not (R/(n+'_trace.csv')).exists():time.sleep(.25)
        time.sleep(.2)
        last(v,tmp,read(R/(n+'_trace.csv')))
