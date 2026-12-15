"""Prepare a self-contained browser view. Input precision retained for headline metrics."""
from assess import *
from residual import extended
def collect(folder):
    records={}
    for base in PANEL:
        if not (folder/(base+'A.npz')).exists():continue
        late=base.startswith('B12') and (folder/('late_'+base+'A.npz')).exists()
        fields={}
        for k in ARMS:
            f=folder/(base+k+'.npz')
            m=json.loads(f.with_suffix('.json').read_text())
            with np.load(f) as d:
                x=trace(extended(folder,base+k) if late else d,m)[0][60:]
                fields[k]=np.rint(1e9*x).astype(int).tolist()
        records[base]=dict(sites=m['sites'],fields=fields)
    return records
if __name__=='__main__':
    outpath=Path(sys.argv[1])
    rec=collect(P/'data')
    if '--partial' not in sys.argv:assert len(rec)==6
    text=(P/'dashboard.html').read_text().replace('__STUDY__',json.dumps(rec,separators=(',',':')))
    outpath.write_text(text)
