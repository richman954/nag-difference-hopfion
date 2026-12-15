"""One row per paired branch. Include both primary and conditional decisions."""
from engine import *
out=P/'tables'
def tab(k):return read(out/(k+'.csv'))
def key(k,i='code'):return {r[i]:r for r in tab(k)}
late={(q['code'],q['horizon']):q for q in tab('extension')}
vis=key('visibility')
loc={(q['code'],q['method']):q for q in tab('locations') if q['mode']=='local97'}
pair=key('pairs','block')
conf=key('confirmation')
rows=[]
def verdict(v):
    return {'first_gap':'reconnection','no_gap':'intact rebound','unresolved':'unresolved','':''}[v]
for z in tab('branches'):
    c=z['code'];b=c[:2]
    d=dict(field=b,branch='undisturbed' if z['arm']=='U' else 'challenged',
       angle_deg=z['angle'],observed_start_97_100=z['observed'],mean_deficit=z['total_loss'],peak_share=z['peak_share'])
    for rule,name in [('combined','motion_field'),('angle_lookup','angle'),('initial','weak_0'),('weak','weak_48')]:
        for a,x in [('predicted','start'),('hit','hit'),('error','error'),('overlap','shared')]:d[name+'_'+x]=loc[c,rule][a]
    d.update(primary_140=verdict(z['verdict']),strict_140=verdict(conf[c]['strict_verdict']),first_join=z['event'],
       rebound_140=z['rebound'],closest_prejoin=z['closest_label'],contact_lead=z['contact_lead'])
    for h in ['160','180']:
        v=late.get((c,h),{})
        d['conditional_'+h]=verdict(v.get('verdict',''))
        d['rebound_'+h]=v.get('rebound','')
    for k in ['initial_rank','weak_rank','near_rank']:d['observed_'+k]=vis[c][k]
    d.update(paired_shift=pair[b]['displacement'],paired_profile_overlap=pair[b]['overlap_fraction'],
             paired_change_pct=pair[b]['net_change_pct'])
    rows.append(d)
write(out/'Forecast_results.csv',rows)
