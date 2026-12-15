"""Retrospective azimuthal resolution check on the unforced trajectories."""
from simulate import *
from features import _core
from quadrature import compressed
def dense():
    results=[]
    for path in sorted(R.glob('D*_observations.csv')):
        for v in read(path):
            n=v['case'];t=int(v['t'])
            h=.625 if n.endswith('r') else H
            src=W/n/f'at{t}.bin'
            assert sha(src)==v['source']
            _,f=energy.load(src,h)
            x,_,_,u,_=_core(f,h)
            arc=(np.arange(30)+int(v['start']))%240
            record=dict(case=n,t=t)
            for r in [1.5,2.5]:
                tag=f'rel{int(10*r)}_net'
                if not int(v['valid'+str(int(10*r))]):raise ValueError('tube invalid')
                z=compressed(f,x[:240],u[:240],arc,h,r)
                assert abs(float(v[tag])-z[tag+'_24'])<1.e-10
                for count in [12,24,48,96]:
                    k=tag+'_'+str(count)
                    record[k]=z[k]
            for count in [12,24,48,96]:
                record['gradnet_'+str(count)]=record['rel25_net_'+str(count)]-record['rel15_net_'+str(count)]
            results.append(record)
    write(R/'angular.csv',results)
    for j in [12,24,48]:
        print(j,sum(np.sign(r['gradnet_'+str(j)])!=np.sign(r['gradnet_96']) for r in results),
              max(abs(r['gradnet_'+str(j)]-r['gradnet_96']) for r in results))
if __name__=='__main__':dense()
