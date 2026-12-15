"""Optional reconstruction of training measurements from earlier study restart files, with t=104 trace equality."""
from match import *
import shutil
T=P/'archive';T.mkdir(exist_ok=True)
def copyin():
    for p in (P.parent/'phase/raw').glob('*_trace.csv'):shutil.copyfile(p,T/p.name)
    for k in ['cases','controls']:shutil.copyfile(P.parent/f'phase/results/{k}.csv',T/f'previous_{k}.csv')
    for r in read(T/'previous_controls.csv'):
        n=r['case']
        if not n.endswith('r'):shutil.copyfile(P.parent/f'phase/raw/{n}_obs.csv',T/f'{n}_obs.csv')
    for n in [v['case'] for v in read(P.parent/'control/raw/enrolled.csv')]:
        for suff,dest in [('trace','trace'),('observations','obs')]:
            shutil.copyfile(P.parent/f'control/raw/{n}_{suff}.csv',T/f'{n}_{dest}.csv')
    for p in (P.parent/'transport/raw').glob('G??[pm]_trace.csv'):shutil.copyfile(p,T/p.name)
def run():
    copyin()
    root=W/'train';root.mkdir(exist_ok=True)
    (root/'gp.cpp').write_text((P/'solver/gp.cpp').read_text().replace('if(resume<0 && tick%','if(resume==80 && tick%'))
    sp.run(['g++','-O3','-ffast-math','-march=native','-mprefer-vector-width=512','-fopenmp','-std=c++17','-DYSPAN=80',root/'gp.cpp','-o',root/'gp'],check=True)
    launch.__globals__['W']=root
    for entry in read(P.parent/'transport/raw/inputs.csv'):
        for sign in 'pm':
            n=entry['parent']+sign
            if (T/f'{n}_obs.csv').exists():continue
            r={k:float(v) for k,v in entry.items() if k!='parent'}
            d=root/n;d.mkdir(exist_ok=True)
            source=P.parent/f'trun/{n}/at80.bin'
            shutil.copyfile(source,d/'state.bin')
            launch(r,d,80,104,H)
            ref=next(v for v in read(T/f'{n}_trace.csv') if float(v['t'])==104)
            m=topcheck.measure(d/'01040.bin',H)
            for k,y in m.items():assert str(y)==ref[k],(n,k,y,ref[k])
            vals=[]
            for t in range(88,105,4):
                path=d/f'at{t}.bin'
                v,_=measure(path,H)
                vals.append(dict(case=n,t=t,source=sha(path),restart=sha(source),**v))
            write(T/f'{n}_obs.csv',vals)
            print(n,flush=True)
            for p in d.glob('*.bin'):p.unlink()
if __name__=='__main__':run()
