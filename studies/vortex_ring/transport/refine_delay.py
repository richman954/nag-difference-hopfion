"""Follow the outcome-selected long-lived G41p on the refined grid, outside all fits."""
from run import *
from outcomes import terminal
from observe import one
import challenge
def run():
    h=.625
    r=next(r for r in design() if r['parent']=='G41')
    n='G41pr';d=W/n
    if not (R/(n+'_motion.npz')).exists():
        base=W/(n+'base')
        launch(r,base,0,0,h)
        e=float(read(base/'diagnostics.csv')[0]['energy'])
        d.mkdir(exist_ok=True);a=np.deg2rad(r['pulse_angle'])
        c=pulse(base/'state.bin',d,h,[12.5,10+8*np.cos(a),-15+8*np.sin(a)],11,6,1)
        launch(r,d,-1,48,h)
        diag=read(d/'diagnostics.csv')
        work=float(diag[0]['energy'])-e
        assert abs(work-6)<.0002
        write(R/(n+'_power.csv'),[dict(case=n,amplitude=c,base=e,work=work,drift48=float(diag[-1]['energy'])-work-e,digest=sha(d/'state.bin'))])
        one(r,n,h)
    if not (R/(n+'_outcome.csv')).exists():
        launch(r,d,48,180,h)
        terminal(n,h)
    # Same intervention tied to the nearest point of the refined state.
    challenge.H=h
    for sign,t in [(-1,48),(-1,80),(1,48)]:
        challenge.trial(r,n,sign,t)
if __name__=='__main__':run()
