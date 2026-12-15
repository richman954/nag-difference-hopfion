"""Supplementary continuation for all eight finest-grid branches only."""
from setup import *
from scipy.spatial import cKDTree
import json
def extend(c):
    folder=rd/('later_'+c)
    result=data/('late_'+c+'.npz')
    if result.exists():return
    orient(c);h=mesh(c);s=folder/'state.bin'
    assert h==5/12 and sha(s)==json.loads((data/(c+'.json')).read_text())['state80']
    launch(folder,c,80,100)
    rows=[]
    for t in range(81,101):
        v=eg.cores.read(folder/('%05d.bin'%(t*10)),h)
        q,m,*_=eg._trace(v,t,h)
        rows.append((q[:240],m[:240],cKDTree(q[240:]).query(q[:240])[0].min()))
    xyz,J,gap=map(np.stack,zip(*rows))
    stats=read(folder/'late.csv')
    checks=[[float(r[k]) for k in ('t','mass','energy')] for r in stats if float(r['t']) in (90,100)]
    assert sha(s)==json.loads((data/(c+'.json')).read_text())['state80']
    np.savez_compressed(result,xyz=xyz,J=J,t=np.arange(81,101),gap=gap,checks=checks)
    print(c,'extended to 100',min(gap),flush=True)
    if not os.environ.get('SPLIT_KEEP'):shutil.rmtree(folder)
if __name__=='__main__':
 for c in sys.argv[1:]:extend(c)
