"""Recover early onsets without changing the 104–300 observation window."""
from simulate import *
import topcheck as tc
from audit import classify,edge,tables
def make():
    W.mkdir(parents=True,exist_ok=True)
    s=(P/'solver/gp.cpp').read_text()
    assert s.count('tick>=104*sub')==1
    (W/'early.cpp').write_text(s.replace('tick>=104*sub','tick>=70*sub'))
    sp.run(['g++','-O3','-ffast-math','-march=native','-mprefer-vector-width=512','-fopenmp','-std=c++17',W/'early.cpp','-o',W/'early'],check=True)
    for v in design():
        if v['family']!='V6' or not v['pad']:continue
        d=W/(v['name']+'_early');d.mkdir(exist_ok=True)
        r=next(a for a in read(T/'accepted.csv') if a['case']==v['source'][:-1])
        h=v['h'];pad=round(v['pad']/h);ny=113+2*pad
        def run(start,end):
            cmd=[W/'early',d,r['theta'],h,5,end,10,r['x'],10,r['radius'],*[r[k] for k in ['A','X','Y','Z','XZ']],0,r['axial'],r['lateral'],-15,np.deg2rad(float(r['phi'])),start,0,v['pad'],0]
            sp.run(list(map(str,cmd)),check=True)
        run(0,0)
        a=np.fromfile(d/'state.bin',dtype=np.float32).reshape(2,ny,ny,((ny+17)//16)*16)
        u=a[...,1:ny+1];theta=np.deg2rad(float(r['pulse_angle']))
        pulse(a,u,d,h,[12.5,10+8*np.cos(theta),-15+8*np.sin(theta)],11,6,1,pad)
        core=u[:,pad:pad+113,pad:pad+113,pad:pad+113]
        assert hashlib.sha256(core.tobytes()).hexdigest()==read(R/(v['source']+'_X40_initial.csv'))[0]['initial_hash']
        run(-1,106)
        tc.ORIGIN=Z0-v['pad'];tc.BOX=np.full(3,80.+2*v['pad'])
        z=[tc.measure(d/f'{t:05d}.bin',h) for t in range(700,1061,2)]
        for i in range(1,len(z)):
            if classify(z[i])!=classify(z[i-1]):
                for j in (i-1,i):assert tc.measure(d/f'{700+2*j:05d}.bin',h,True)==z[j]
        write(R/(v['name']+'_early.csv'),z)
        print(v['name'],[(k['t'],classify(k)) for j,k in enumerate(z) if not j or classify(k)!=classify(z[j-1])],flush=True)
        for f in d.glob('*.bin'):f.unlink()
def check(dest):
    out=[]
    for v in design():
        if v['family']!='V6' or not v['pad']:continue
        n=v['name'];a=read(R/(n+'_early.csv'));b=read(R/(n+'_trace.csv'))
        assert len(a)==181 and a[-11:]==b[:11]
        q=a[:-11]+b
        starts=[]
        for i in range(1,len(q)-5):
            if classify(q[i-1])=='separate' and all(classify(y)=='joined' for y in q[i:i+6]) and edge(q[i-1],q[i])[1]:
                starts.append(float(q[i]['t']))
        out.append(dict(case=n,overlap=11,first_join=starts[0] if starts else '',joins=len(starts),unknown=sum(classify(r)=='other' for r in a),state104=classify(b[0])))
    tables(dest,'early_check',out)
if __name__=='__main__':
    if sys.argv[1:]==['run']:make()
    else:check(Path(sys.argv[1]) if len(sys.argv)>1 else S)
