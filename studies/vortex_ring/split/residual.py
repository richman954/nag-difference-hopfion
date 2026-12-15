"""Unselected late records, read separately after primary analysis."""
from assess import *
import tracking

def extended(folder,k):
    with np.load(folder/('late_'+k+'.npz')) as f,np.load(folder/(k+'.npz')) as early:
        a={j:np.concatenate([early[j],f[j]])for j in ('xyz','J','gap','t','checks')}
        np.testing.assert_array_equal(a['t'],np.arange(101))
        assert a['gap'].min()>0 and np.isfinite(a['xyz']).all()
        a['tracked']=tracking.sample(np.log(a['J']),tracking.track(a['xyz'],48))
        np.testing.assert_array_equal(a['tracked'][:81],early['tracked'])
    return a
def follow(base,folder):
    allrows=[];series=[]
    u=extended(folder,base+'U')
    ref=u['tracked'][46:49].mean(0)
    ud=(ref-u['tracked']).clip(0)
    for arm in ARMS:
        code=base+arm
        a=u if arm=='U' else extended(folder,code)
        m=json.loads((folder/(code+'.json')).read_text())
        D,signed,parts=trace(a,m)
        rms=np.sqrt(((a['tracked']-u['tracked'])**2).mean(1))
        peak=rms[48:81].max()
        ck=a['checks'];wk=m['added']
        row=dict(code=code,min_gap_81_100=a['gap'][81:].min(),min_J_81_100=a['J'][81:].min(),
            late_paired_error_pct=100*max(abs(ck[-2:,2]-u['checks'][-2:,2]-wk))/wk if wk else '',
            peak_rms_48_80=peak,rms80=rms[80],rms100=rms[100],mean_tail_rms=rms[96:].mean(),
            rms100_pct_initial_peak=100*rms[-1]/peak if wk else '',signed_end=signed[-1].mean(),
            whole_end=D[-1].mean(),whole_end_net=(D-ud)[-1].mean())
        for lo,hi in [(60,80),(80,100),(60,100),(96,100)]:
            for k in ('whole','primary','secondary','both','other'):
                row[f'{k}_{lo}_{hi}']=area(D[:,parts[k]].mean(1),lo,hi)
                row[f'{k}_net_{lo}_{hi}']=area((D-ud)[:,parts[k]].mean(1),lo,hi)
        allrows.append(row)
        for i in range(48,101):
            series.append(dict(code=code,t=i,deficit=D[i].mean(),net=(D[i]-ud[i]).mean(),rms=rms[i],
                     positive=(D[i]-ud[i]).clip(0).mean(),avoided=(ud[i]-D[i]).clip(0).mean(),
                     gap=a['gap'][i],target_net=(D[i]-ud[i])[parts['both']].mean(),other_net=(D[i]-ud[i])[parts['other']].mean()))
    return allrows,series
if __name__=='__main__':
    r=[];s=[]
    for b in ('B1263','B1259'):
        if '--partial' in sys.argv and not (P/'data'/('late_'+b+'A.npz')).exists():continue
        rows,series=follow(b,P/'data');r+=rows;s+=series
    if r:
        write(P/'data'/'followup.csv',r);write(P/'data'/'tail.csv',s)
        for x in r:print(x['code'],*[round(x[k],6) for k in ('whole_net_60_80','whole_net_80_100','whole_net_60_100','whole_net_96_100','whole_end_net','rms100')])
