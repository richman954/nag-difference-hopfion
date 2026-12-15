from simulate import *
from scipy.spatial import cKDTree
def gate():
    rows=[]
    for r in designs():
        code=r['case']
        with np.load(R/(code+'_early.npz')) as d:
            assert np.array_equal(d['t'],np.arange(49)) and abs(d['drift'])<.001
            j=cKDTree(d['line']).query(d['x'])[0].argmin()
            assert abs((j-r['sector']*60+120)%240-120)<12
            assert str(d['digest'])==sha(W/code/'state.bin')
            rows.append(dict(case=code,nearest=j,drift=float(d['drift']),digest=str(d['digest'])))
    write(R/'gate.csv',rows)
if __name__=='__main__':gate()
