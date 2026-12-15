"""Topology is scored without access to the predictor. Preserve decision frames."""
from setup import *
import topcheck
def topology(d,c):
    report=data/(c+'_trace.csv')
    v=topcheck.report(d,h,c,report)
    # Include samples bracketing the entire persistence test or the minimum and tail.
    if v['t_first']!='':
        ticks=[t for t in topcheck.TICKS if v['t_first']-.25<=t/10<=v['t_first']+1.01]
        ticks+= [int(round(10*v['t_before'])),1400]
    else:
        ticks=[610,1300,1400]
        if v['t_min']!='':ticks.append(round(10*v['t_min']))
    pack={}
    for ti in set(ticks):
        path=d/f'{ti:05d}.bin'
        pack[f't{ti}']=np.fromfile(path,dtype=topcheck.DTYPE)
    np.savez_compressed(data/(c+'_support.npz'),**pack)
    return v
def extract(c):
    b=c[:2];orient(b)
    d=rd/c
    v=topology(d,c)
    rows=[]
    reason=''
    end=100
    if v['t_first']!='':end=max(100,int(np.ceil(v['t_first']))-1)
    for t in range(49,end+1):
        try:
            x,j,s,g,line=observe(d,t)
        except (ValueError,AssertionError,IndexError,np.linalg.LinAlgError) as err:
            reason=f't={t} {type(err).__name__}: {err}'
            break
        rows.append((x,j,s,g))
    assert len(rows)>0
    x,j,s,g=map(np.stack,zip(*rows))
    np.savez_compressed(data/(c+'_late.npz'),t=np.arange(49,49+len(x)),xyz=x,J=j,sv=s,sep=g,reason=reason)
    print(c,v,'geometry until',48+len(x),reason,flush=True)
    (data/(c+'_done')).write_text(c)
    if not os.environ.get('KEEP_FIELDS'):shutil.rmtree(d)
if __name__=='__main__':extract(sys.argv[1])
# Optional diagnostic only after measurement files have closed.
if __name__=='__main__' and (P/'watch_one.py').exists():
    from watch_one import show
    show(sys.argv[1])
