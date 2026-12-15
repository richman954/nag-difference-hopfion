"""Read complete snapshots after each solver run. Retain measurements and ordered curves."""
from simulate import *
import time
from topology import extract, state
def process(v):
    n=v['name'];d=W/n
    low=Z0-v['pad'];high=Z0+80+v['pad']+[v['extra'],0,0]
    trace,shapes,curves=extract(d,n,v['h'],low,high)
    if n.endswith('X40'):
        ref=read(T/(v['source']+'_trace.csv'))
        pairs=list(zip(trace[:581],[row for row in ref if int(round(10*float(row['t'])))%2==0],strict=True))
        summary=[]
        for a,b in pairs:
            summary.append(dict(t=a['t'],equal=int(all(str(a[k])==b[k] for k in a)),same_state=int(state(a)==state(b)),diff_length=abs(a['open_length']-float(b['open_length']))))
        write(R/(n+'_baseline.csv'),summary)
        print('control',n,sum(x['equal'] for x in summary),sum(x['same_state'] for x in summary),max(x['diff_length'] for x in summary),flush=True)
    if shapes:write(R/(n+'_shapes.csv'),shapes);write(R/(n+'_curves.csv'),curves)
    print(n,[(v['snapshot'],v['t'],round(v['length'],2)) for v in shapes],sum(state(v)<0 for v in trace),flush=True)
    write(R/(n+'_trace.csv'),trace)
    for k in range(1040,3001,2):(d/f'{k:05d}.bin').unlink()
if __name__=='__main__':
    for v in design():
        if (R/(v['name']+'_trace.csv')).exists():continue
        d=W/v['name']
        if 'wait' in sys.argv:
            for _ in range(3600):
                if (d/'ready').exists():break
                time.sleep(1)
        if not (d/'ready').exists():raise ValueError('missing run '+v['name'])
        process(v)
