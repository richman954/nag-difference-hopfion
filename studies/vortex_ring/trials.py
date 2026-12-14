from engine import *
import energy,earlygrid as eg, json
import tracking, select_arc
rd=Path(os.environ.get('DIST_WORK','/dev/shm/distgp'))
rd.mkdir(parents=True,exist_ok=True)
raw=P/'raw';out=P/'output'
fresh=['G63','G59','G68','G61','G49','G40','G33','G28']
angles={c:-int(c[1:]) for c in fresh+['B66']}
h=.5
def orient(c):
 a=np.deg2rad(angles[c[:3]])
 eg.n=np.array([-np.sin(a),np.cos(a),0]);eg.axes=np.stack([eg.n,[0,0,1]])
def launch(d,c,start,stop,collect=False):
 args=[rd/'gp',d,angles[c[:3]],h,10,stop,10,-20,0,8,0,0,0,0,0,0,0,0,0,1,start]
 env=dict(os.environ)
 if collect:env['CROP']='1'
 sp.run(list(map(str,args)),check=True,env=env)
def get(c,k):return dict(np.load(raw/(c+'_'+k+'.npz')))
def metadata(c):return json.loads((raw/(c+'_info.json')).read_text())
def prefix(c):
 orient(c);p=rd/c;p.mkdir(exist_ok=True)
 if not (p/'input48').exists():
    launch(p,c,0,48);shutil.copyfile(p/'state.bin',p/'input48')
 return p
def collect(c):
 orient(c);p=rd/c;v=eg.readcase(p,h)
 np.savez_compressed(raw/(c+'_early.npz'),**v)
 z=dict(code=c,angle=angles[c[:3]],state48=sha(p/'input48'),state60=sha(p/'state.bin'),energy60=float(read(p/'late.csv')[-1]['energy']))
 (raw/(c+'_info.json')).write_text(json.dumps(z,indent=2))
 print(c,'verified early observations',flush=True)
def base(c):
 p=prefix(c)
 shutil.copyfile(p/'input48',p/'state.bin')
 launch(p,c,48,60)
 collect(c)
 if c not in ('G63','G59','B66'):
    (p/'input48').unlink()
    for f in p.glob('0*.bin'):f.unlink()
if __name__=='__main__':
 for c in sys.argv[1:]:
    if c=='build':build(rd)
    else:base(c)
