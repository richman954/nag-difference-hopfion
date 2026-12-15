"""Conditional follow-up. Keep primary outputs and the original horizon intact."""
from setup import *
import topcheck,confirm,pulse
def eligible():
    for b in blocks:
        if any(topcheck.replay(data/(b+k+'_trace.csv'))['verdict']=='unresolved' for k in 'UP'):
            yield from (b+'U',b+'P')
def compile_long():
    code=(P/'solver.cpp').read_text()
    assert code.count('tick<=140*sub')==1
    (rd/'follow.cpp').write_text(code.replace('tick<=140*sub','tick<=180*sub'))
    sp.run(['g++','-O3','-fopenmp','-std=c++17','-ffast-math','-march=native','-mprefer-vector-width=512','-DYSPAN=75',rd/'follow.cpp','-o',rd/'follow'],check=True)
def clocks(end):
    return tuple(range(610,750,10))+tuple(range(750,end*10+1,2))
def validate(c,rows):
    old=read(data/(c+'_trace.csv'))
    assert len(old)==340 and len(rows)==540
    for s,t in zip(old,rows):
        for k in s:
            if str(s[k])!=str(t[k]):
                assert s[k]!='' and t[k]!='' and abs(float(s[k])-float(t[k]))<1e-8,(c,s,t)
def rerun(c):
    b=c[:2];d=rd/('ext_'+c);d.mkdir(exist_ok=True)
    meta=json.loads((data/(c+'.json')).read_text())
    st=d/'state.bin';shutil.copyfile(rd/b/'state.bin',st)
    assert sha(st)==meta['state48']
    for e in meta['events']:
        t=e['t'];tmp=d/'modified'
        probe=pulse.emit(st,tmp,h,-1,e['target'],np.array(e['center']),2.6)
        assert probe['phase']==e['phase'] and probe['added']==e['added']
        tmp.replace(st)
        if t<56:launch(b,d,t,t+1)
    angle,*args=designs[b].values()
    sp.run(list(map(str,[rd/'follow',d,angle,h,10,180,10,*args,0,0,0,0,1,56 if meta['events'] else 48])),check=True)
    ticks=clocks(180)
    q=[topcheck.measure(d/f'{t:05d}.bin',h) for t in ticks]
    validate(c,q)
    write(data/(c+'_long.csv'),q)
    keep={1600,1800,1500,1700}
    for end in (160,180):
        report=classify(q,end,c);print(report,flush=True)
        if report['t_first']!='':
            keep.update(t for t in ticks if report['t_first']-.21<=t/10<=report['t_first']+1.01)
    np.savez_compressed(data/(c+'_extra.npz'),**{f't{i}':np.fromfile(d/f'{i:05d}.bin',dtype=topcheck.DTYPE) for i in sorted(keep)})
    shutil.rmtree(d)
def classify(q,end,c):
    ticks=clocks(end);q=q[:len(ticks)]
    case=topcheck.classify(q,c,ticks)
    verdict=case['verdict'];increase=''
    # Replace only the absolute horizon of the original separation calculation.
    if case['n_single']==len(q):
        increase=float(np.mean([float(v['gap']) for v in q if float(v['t'])>=end-10])-case['min_gap'])
        verdict='no_gap' if case['t_min']<end-10 and case['min_margin']>3 and increase>=1 else 'unresolved'
    # Independent second assessment directly from the count and gap columns.
    r=[confirm.checked(row,t//2) for row,t in zip(q,ticks,strict=True)]
    strict=ref='unresolved'
    split=next((i for i,v in enumerate(r) if v[0]!=1),len(r))
    if split==len(r):
        i=min(range(len(r)),key=lambda j:r[j][2])
        tail=[v[2]-r[i][2] for t,v in zip(ticks,r) if t>=10*(end-10)]
        assert len(tail)==51
        if ticks[i]<10*(end-10) and min(v[3] for v in r)>3 and sum(tail)/51>=1:
            ref='no_gap'
            if min(tail[-1],tail[-6],tail[-11])>=1:strict=ref
    elif split>0 and r[split][0]==0:
        v=r[split-1]
        if v[2]<=2 and v[3]>3 and r[split][1]-v[1]>=v[4]/2:
            last=split
            while last+1<len(r) and r[last+1][0]==0:last+=1
            dur=ticks[last]-ticks[split]
            if dur>=10:ref='first_gap'
            if dur>=20:strict='first_gap'
    assert ref==verdict,(c,end,ref,verdict)
    return dict(code=c,horizon=end,verdict=verdict,strict=strict,rebound=increase,
        gap_min=case['min_gap'],t_min=case['t_min'],t_first=case['t_first'],min_wall=case['min_margin'])
def replay():
    rows=[]
    for c in eligible():
        q=read(data/(c+'_long.csv'));validate(c,q)
        with tempfile.TemporaryDirectory() as tmp,np.load(data/(c+'_extra.npz')) as f:
            for key in f.files:
                t=int(key[1:]);path=Path(tmp)/f'{t:05d}.bin'
                f[key].tofile(path);full=topcheck.measure(path,h,full=True)
                old=q[clocks(180).index(t)]
                for k,v in full.items():
                    if v=='':assert old[k]==''
                    else:assert abs(float(old[k])-v)<1.e-8
        rows.extend(classify(q,t,c) for t in (140,160,180))
    if rows:write(P/'tables/extension.csv',rows)
    print('Conditional follow-up rows',len(rows))
if __name__=='__main__':
    if len(sys.argv)>1 and sys.argv[1]=='build':compile_long()
    elif len(sys.argv)>1 and sys.argv[1]=='list':print(*eligible())
    elif len(sys.argv)>1:rerun(sys.argv[1])
    else:replay()
