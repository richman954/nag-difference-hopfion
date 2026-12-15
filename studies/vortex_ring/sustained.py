"""Field intervention on the previously selected target. No topology read."""
from trials import *
from forecast import freeze
from pulse import emit
SCHEDULE=[.032,.234,.115,.266,.034,.145,.900,.900,.900]
def build_train():
 s=(rd/'variant.cpp').read_text()
 s=s.replace('resume>=48 && end==60 && tick%2==0','resume>=48 && end<=60 && tick%2==0 && (tick!=end*sub || end==60)')
 s=s.replace('end==60 || end==48','end<=60 && end>=48')
 s=s.replace('tick<=60*sub?.76:.70','tick<=60*sub?.85:.70')
 f=rd/'train.cpp';f.write_text(s)
 sp.run(['g++','-O3','-march=native','-mprefer-vector-width=512','-ffast-math','-fopenmp','-std=c++17','-DYSPAN=75',f,'-o',rd/'train'],check=True)
def phase(d,c,t,next_time):
 cmd=[rd/'train',d,angles[c[:3]],h,10,next_time,10,-20,0,8,0,0,0,0,0,0,0,0,0,1,t]
 sp.run(list(map(str,cmd)),check=True,env=dict(os.environ,CROP='1'))
def branch(c):
 b=c[:3];kind=c[-1];orient(b)
 d=rd/c;d.mkdir(exist_ok=True);p=rd/b;z=get(b,'early')
 f=freeze(b);x=z['xyz'][48]
 arcs={'O':int(f['original']),'N':int(f['weakest']),'A':int(f['away']),'F':int(f['neighbor'])}
 ids=(arcs['A' if kind=='A' else 'N']+np.arange(30))%240
 mid=x[ids[14:16]].mean(0);v=mid-x.mean(0);center=mid+7.8*v/np.linalg.norm(v)
 assert np.min(np.linalg.norm(x-center,axis=1))>7.3
 prepare_crop(d,h,z)
 state=d/'state.bin'
 shutil.copyfile(p/'input48',state)
 for i in range(48):
    n='%05d.bin'%(10*i)
    if not (d/n).exists():(d/n).symlink_to(p/n)
 assert not (d/'crop.bin').exists()
 events=[]
 if kind=='U':phase(d,c,48,60)
 else:
    for i,a in enumerate(SCHEDULE):
        # Pre-kick check on both traced components, including their nearest points.
        folder=p if i==0 else d
        q=eg._trace(eg._snapshot(folder,48+i,h),48+i,h)[0]
        guard=np.min(np.linalg.norm(q-center,axis=1))-2.6
        assert guard>4,guard
        temp=d/'temp.bin';info=emit(state,temp,h,-1,a,center,2.6)
        temp.replace(state)
        events.append(dict(t=48+i,zero_guard=float(guard),**info))
        phase(d,c,48+i,49+i if i<8 else 60)
 z1=eg.readcase(d,h)
 for k in ['xyz','J','gap']:assert np.array_equal(z1[k][:49],z[k][:49])
 if kind=='U':
    for k in ['xyz','J','gap']:assert np.array_equal(z1[k],z[k])
 if events:
    dist=np.min(np.linalg.norm(z1['xyz'][48:57]-center,axis=2),axis=1)
    assert (dist>6.6).all()
    for r,x in zip(events,dist):r['core_clearance']=float(x-2.6)
 info=dict(code=c,angle=angles[b],arcs=arcs,state48=sha(p/'input48'),state60=sha(state),events=events,added=sum(v['added'] for v in events),center=center.tolist(),energy60=float(read(d/'late.csv')[-1]['energy']))
 (raw/(c+'_info.json')).write_text(json.dumps(info,indent=2))
 np.savez_compressed(raw/(c+'_early.npz'),**z1)
 print(c,info['added'],[round(v['phase'],4) for v in events],flush=True)
if __name__=='__main__':
 for c in sys.argv[1:]:
    if c=='build':build_train()
    else:branch(c)
