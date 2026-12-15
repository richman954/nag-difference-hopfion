"""Generate only initial fields through time 48. Late evolution is a separate call."""
from engine import *
import earlygrid as eg
import energy,tracking,json
from scipy.spatial import cKDTree
rd=Path(os.getenv('LATENT_WORK','/dev/shm/latent8'))
data=P/'raw'
h=.5
nominal=(-66.5,-65.,-63.6,-62.8,-60.3,-59.8,-59.3,-58.9)
blocks=[f'R{i+1}' for i in range(len(nominal))]
def design(i):
    rng=np.random.default_rng(np.random.SeedSequence([418726,i]))
    jitter=rng.uniform(-1,1,size=9)*[.15,.35,.4,.12,.115,.08,.08,.08,.08]
    return dict(zip(('angle','x','y','R','A','X','Y','Z','XZ'),np.round(np.array([nominal[i],-20,0,8,0,0,0,0,0])+jitter,7)))
designs={b:design(i) for i,b in enumerate(blocks)}
def orient(b):
    a=np.deg2rad(designs[b]['angle'])
    eg.n=np.array([-np.sin(a),np.cos(a),0]);eg.axes=np.stack([eg.n,[0,0,1]])
def build():
    data.mkdir(exist_ok=True);rd.mkdir(exist_ok=True,parents=True)
    sp.run(['g++','-O3','-fopenmp','-std=c++17','-ffast-math','-march=native','-mprefer-vector-width=512','-DYSPAN=75',P/'solver.cpp','-o',rd/'gp'],check=True)
def launch(b,d,first,last):
    angle,*args=designs[b].values()
    sp.run(list(map(str,[rd/'gp',d,angle,h,10,last,10,*args,0,0,0,0,1,first])),check=True)
def observe(d,t):
    v=eg.cores.read(d/('%05d.bin'%(t*10)),h)
    q,J,sv,D,dx,err=eg._trace(v,t,h)
    x=q[:240];line=q[240:];sep=cKDTree(line).query(x)[0]
    return x,J[:240],sv[:240],sep,line
def pre(b):
    orient(b);d=rd/b;d.mkdir(exist_ok=True)
    if not (d/'state.bin').exists():launch(b,d,0,48)
    rows=[observe(d,t) for t in range(49)]
    x,j,s,g=map(np.stack,zip(*(row[:4] for row in rows)))
    np.savez_compressed(data/(b+'_early.npz'),t=np.arange(49),xyz=x,J=j,sv=s,sep=g,
        line48=rows[48][4],state48=sha(d/'state.bin'))
    shutil.copyfile(d/'diagnostics.csv',data/(b+'_energy.csv'))
    print(b,designs[b]['angle'],sha(d/'state.bin'),np.min(g),flush=True)
    for f in d.glob('0*.bin'):f.unlink()
if __name__=='__main__':
 for b in sys.argv[1:]:
    if b=='build':build()
    elif b=='all':
        for k in blocks:pre(k)
    else:pre(b)
