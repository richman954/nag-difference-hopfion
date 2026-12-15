"""Advance one sealed starting state, with or without an upstream phase disturbance."""
from setup import *
from pulse import emit
weights=.36*np.array([.032,.234,.115,.266,.034,.145,.900,.900,.900])
def solve(code):
    b=code[:2];k=code[2];assert k in ('U','P')
    orient(b)
    rows={r['block']:r for r in read(P/'tables/forecasts.csv')}
    assert set(rows)==set(blocks)
    row=rows[b];p=rd/b;d=rd/code;d.mkdir(exist_ok=True)
    if (data/(code+'.json')).exists():return
    field=d/'state.bin'
    shutil.copyfile(p/'state.bin',field);assert sha(field)==row['state48']
    center=np.array([float(row[j]) for j in ('cx','cy','cz')])
    with np.load(data/(b+'_early.npz')) as z:
        q=np.vstack([z['xyz'][48],z['line48']])
    events=[]
    if k=='P':
        for j,work in enumerate(weights):
            if j:
                x,_,_,_,line=observe(d,48+j)
                q=np.vstack([x,line])
            margin=float(np.min(np.linalg.norm(q-center,axis=1))-2.6)
            assert margin>4
            tmp=d/'tmp.bin'
            info=emit(field,tmp,h,-1,work,center,2.6)
            tmp.replace(field)
            events.append(dict(t=48+j,margin=margin,**info))
            launch(b,d,48+j,49+j if j<8 else 140)
    else:launch(b,d,48,140)
    spent=sum(e['added'] for e in events)
    assert abs(spent-(1.26936 if k=='P' else 0))<1.e-6
    records=read(d/'late.csv')
    assert float(records[-1]['t'])==140
    assert all((d/f'{t*10:05d}.bin').is_file() for t in range(49,141))
    checks=[{j:float(a[j]) for j in ['t','mass','energy']} for a in records if float(a['energy']) and float(a['t'])>=60]
    assert [r['t'] for r in checks]==list(range(60,141,10))
    meta=dict(code=code,state48=row['state48'],spent=spent,events=events,checks=checks)
    (data/(code+'.json')).write_text(json.dumps(meta,indent=2))
    print(code,spent,checks[-1],flush=True)
if __name__=='__main__':solve(sys.argv[1])
