"""Optional reconstruction of the historical training subset from the previous study."""
from prep import *
def stage(older):
    for folder,pattern in [('archive','*_obs.csv'),('raw','V*0c_obs.csv')]:
        d=older/folder
        for p in sorted(d.glob(pattern)):
            n=p.name.split('_')[0]
            q=[z for z in read(p) if int(z['t']) in [88,92,96,100,104]]
            cols='t gap point_gap axial lateral curvature radius speed closing projection logJ logsv'.split()
            write(T/p.name,[{k:z[k] for k in cols} for z in q])
            for tr in [n]+([n+'_112n',n+'_112f'] if n.startswith('P') else []):
                rows=[z for z in read(d/(tr+'_trace.csv')) if 104<=float(z['t'])<=180 and not round(float(z['t'])*10)%2]
                assert len(rows)==381,tr
                write(T/(tr+'_trace.csv'),rows)
if __name__=='__main__':stage(Path(sys.argv[1]))
