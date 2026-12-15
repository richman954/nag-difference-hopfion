"""Matched sensitivity contrasts against existing backgrounds. Never pool results."""
from engine import *
from shared import matched
def tab(path,key='code'):
    return {r[key]:r for r in read(P/path)}
def obs(path,mode,method):
    return {r['code']:r for r in read(P/path) if r['mode']==mode and r['method']==method}
def dist(i,j):return abs((int(i)-int(j)+120)%240-120) if i!='' and j!='' else ''
def tag(x):
    return {'first_gap':'reconnection','no_gap':'intact rebound','unresolved':'unresolved','':''}[x]
def run():
    a='tables/'
    b='offset/tables/'
    f={**tab(a+'forecasts.csv','block'),**tab(b+'forecasts.csv','block')}
    r={**tab(a+'branches.csv'),**tab(b+'branches.csv')}
    conf={**tab(a+'confirmation.csv'),**tab(b+'confirmation.csv')}
    late={}
    for d in [a,b]:
        if (P/d/'extension.csv').is_file():
            late.update({(q['code'],q['horizon']):q['verdict'] for q in read(P/d/'extension.csv')})
    scores={k:{**obs(a+'locations.csv',k,'combined'),**obs(b+'locations.csv',k,'combined')} for k in ['absolute','uniform','local90','local80']}
    rows=[]
    for i,amount in [('3',1.15),('5',-1.80)]:
        shared=matched(i)
        x,y=f['R'+i],f['X'+i]
        assert all(x[t]==y[t] for t in ['angle','R','A','X','Y','Z','XZ','angle_lookup'])
        ang=np.deg2rad(float(x['angle']))
        shift=np.array([float(y[t])-float(x[t]) for t in 'xy'])
        np.testing.assert_allclose(shift,amount*np.array([-np.sin(ang),np.cos(ang)]),atol=1.e-12,rtol=0)
        for k in ['R','X']:
            d=k+i;z=f[d]
            for arm in 'UP':
                c=d+arm;old=r['R'+i+arm];v=r[c];loc=v['observed']
                assert v['verdict']==conf[c]['verdict']
                row=dict(field=d,reference='R'+i,branch=arm,transverse_shift=amount if k=='X' else 0,angle=z['angle'],
                        projected_gap=z['projected_gap'],motion_field=z['combined'],angle_rule=z['angle_lookup'],
                        weak0=z['initial'],weak48=z['weak'],observed_97_100=loc,
                        shift_from_original=dist(loc,old['observed']),motion_hit=v['forecast_hit'],
                        angle_hit=int(dist(z['angle_lookup'],loc)<=15) if loc else '',
                        original_weak_hit=int(dist(z['initial'],loc)<=15) if loc else '',
                        early_weak_hit=int(dist(z['weak'],loc)<=15) if loc else '',
                        primary=tag(v['verdict']),strict=tag(conf[c]['strict_verdict']),first_join=v['event'],
                        rebound_140=v['rebound'],followup160=tag(late.get((c,'160'),'')),followup180=tag(late.get((c,'180'),'')))
                for mode,values in scores.items():
                    row[mode]=values.get(c,{}).get('observed','')
                row.update(shared[c])
                if loc and row['exploratory_end']==100:
                    assert row['shared_peak']==int(loc) and row['shared_absolute']==int(row['absolute'])
                rows.append(row)
    write(P/b/'Offset_results.csv',rows)
if __name__=='__main__':run()
