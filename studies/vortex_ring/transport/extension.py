"""An independent challenge on other obliquities. Designed after the first primary sectors."""
from run import *
import observe
from measures import extract
from outcomes import terminal
def other_angles():
    rows=[]
    for i,ang in enumerate([7,68,97,158,187,248,277,338]):
        rng=np.random.default_rng([127562,i])
        b=[17.02,17.33,17.27,17.59,17.54,17.08,17.14,17.21][i]
        rows.append(dict(parent=f'X{i}',theta=ang,sector=i,x=-10.+rng.uniform(-.25,.25),
           radius=8+rng.uniform(-.12,.12),axial=rng.uniform(8.93,9.99),lateral=b+rng.uniform(-.03,.03),
           phi=rng.uniform(0,360),pulse_angle=ang+rng.uniform(-25,25),
           **dict(zip(['A','X','Y','Z','XZ'],rng.uniform(-.11,.11,5)))))
    return rows
def start():
    data=[]
    write(R/'external_inputs.csv',other_angles())
    for i,r in enumerate(other_angles()):
        n=r['parent'];d=W/n
        if not (R/(n+'_motion.npz')).exists():
            base=W/(n+'base')
            launch(r,base,0,0,H)
            e=float(read(base/'diagnostics.csv')[0]['energy'])
            d.mkdir(exist_ok=True);a=np.deg2rad(r['pulse_angle'])
            c=pulse(base/'state.bin',d,H,[12.5,10+8*np.cos(a),-15+8*np.sin(a)],11,6,[1,-1,-1,1,-1,1,1,-1][i])
            launch(r,d,-1,48,H)
            diags=read(d/'diagnostics.csv')
            work=float(diags[0]['energy'])-e
            assert abs(work-6)<.0002
            write(R/(n+'_power.csv'),[dict(case=n,amplitude=c,base=e,work=work,drift48=float(diags[-1]['energy'])-work-e,digest=sha(d/'state.bin'))])
            observe.one(r,n,H)
        row,_=extract(n)
        data.append(dict(case=n,parent=n,sector=i,degrees=r['theta'],**row))
    write(R/'external_present.csv',data)
def advance():
    for r in other_angles():
        n=r['parent'];d=W/n
        if (R/(n+'_outcome.csv')).exists():continue
        assert sha(d/'state.bin')==read(R/(n+'_power.csv'))[0]['digest']
        launch(r,d,48,180,H)
        terminal(n,H)
if __name__=='__main__':
    if sys.argv[1]=='early':start()
    else:advance()
