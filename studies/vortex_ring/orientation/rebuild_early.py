"""Optional regeneration of earlier accepted backgrounds in a fresh, empty solver directory."""
from pathlib import Path
import tempfile
import numpy as np
from recover import H,root,p,step,observation,build
from measure import save,series
def rest():
    for spec in p.design()[1:]:
        for m in 'cf':
            h=H[m];cases=[r for r in p.read(p.R/'features.csv') if r['case'][:2]==spec['family'] and r['case'][-1]==m]
            if not cases:continue
            with tempfile.TemporaryDirectory(dir=root) as work:
                d=Path(work);step(spec,m,d,0,0)
                a,u=p.full(d/'state.bin',h)
                q=np.deg2rad(spec['pulse_angle'])
                p.pulse(a,u,d,h,[12.5,10+8*np.cos(q),-15+8*np.sin(q)],11,6,1,round(5/h))
                step(spec,m,d,-1,88)
                base=d/'at88.bin'
                for r in cases:
                    case=r['case']
                    save(case[:2]+m+'_88',base,h,r['at88'],case,88)
                    obs,g=observation(base,h,case,88)
                    i=(int(obs['start'])+15)%240
                    a,u=p.full(base,h)
                    sub=d/case;sub.mkdir()
                    p.pulse(a,u,sub,h,g['xyz'][i],5,.4/4**int(case[3]),1 if case[2]=='p' else -1,round(5/h))
                    step(spec,m,sub,88,104)
                    save(case+'_104',sub/'at104.bin',h,r['at104'],case,104)
if __name__=='__main__':
    import os
    if os.environ.get('PREEXISTING') or (root.exists() and any(root.iterdir())) or any(Path('samples').iterdir()) or Path('preparation').exists():
        raise SystemExit('Use a fresh working directory and a new empty AXIS_TMP. Unset PREEXISTING.')
    p.compile_gp()
    for m in 'xtcf':build(m)
    series();rest()
