"""Post-cutoff connectivity. Readers do not consume geographic forecasts or flow."""
from trials import *
import topcheck
def run(c):
    d=rd/c;state=d/'state.bin';info=metadata(c)
    assert sha(state)==info['state60']
    with tempfile.TemporaryDirectory(dir=rd) as tmp:
        v=Path(tmp);(v/'state.bin').symlink_to(state.resolve())
        launch(v,c,60,140)
        assert sha(state)==info['state60']
        shutil.copyfile(v/'late.csv',P/'logs'/(c+'_late.csv'))
        r=topcheck.report(v,h,c,raw/(c+'_trace.csv'))
        print(c,'classified',r['verdict'],r['t_first'],r['rebound'],flush=True)
    if c not in ('G63','G59'):state.unlink()
if __name__=='__main__':
 for c in sys.argv[1:]:run(c)
