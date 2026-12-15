"""Lossless storage of common prefixes and measured trajectories."""
from engine import *
from zipfile import ZipFile, ZIP_DEFLATED
from io import BytesIO
import tracking
def packed(src,dest):
    with np.load(src) as f:
        a=dict(f)
    ctrl=src.stem.endswith('U')
    # Split only arrays checked equal against the stored U by analysis.py.
    for k in ('xyz','J','gap','tracked'):
        if not ctrl: a[k]=a[k][49:]
    if not ctrl:a['vel']=a['vel'][47:]
    with ZipFile(dest,'w',compression=ZIP_DEFLATED,compresslevel=6) as z:
        for k,v in a.items():
            buf=BytesIO();np.save(buf,np.asarray(v),allow_pickle=False)
            z.writestr(k+'.npy',buf.getvalue())
def unpack(src,dest):
    dest.mkdir(exist_ok=True)
    for f in src.glob('late_*.npz'):shutil.copyfile(f,dest/f.name)
    for f in sorted(src.glob('B*.npz')):
        with np.load(f) as val:a=dict(val)
        if not f.stem.endswith('U'):
            with np.load(src/(f.stem[:-1]+'U.npz')) as u:
                for k in ('xyz','J','gap','tracked','vel'):
                    a[k]=np.concatenate((u[k][:47 if k=='vel' else 49],a[k]))
        np.savez_compressed(dest/f.name,**a)
        shutil.copyfile(f.with_suffix('.json'),dest/f.with_suffix('.json').name)
if __name__=='__main__':
 if sys.argv[1]=='pack':
    dest=Path(sys.argv[2]);dest.mkdir(exist_ok=True)
    for f in (P/'data').glob('late_*.npz'):shutil.copyfile(f,dest/f.name)
    for f in (P/'data').glob('B*.npz'):
        packed(f,dest/f.name)
        shutil.copyfile(f.with_suffix('.json'),dest/f.with_suffix('.json').name)
 elif sys.argv[1]=='unpack':unpack(Path(sys.argv[2]),Path(sys.argv[3]))
 else:raise ValueError('Specify pack <dir> or unpack <fromdir> <todir>.')
