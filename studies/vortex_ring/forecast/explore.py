"""Generate a self-contained browser comparison with native disclosure controls."""
from pathlib import Path
from math import sin,cos,pi,ceil
import csv,sys
P=Path(__file__).resolve().parent
A=P/'tables'
def read(k):
    with (A/(k+'.csv')).open() as f:return list(csv.DictReader(f))
def key(k,f='code'):return {r[f]:r for r in read(k)}
def fmt(v,p=1):return f'{float(v):.{p}f}'.replace('-','−')
def pc(v):return fmt(float(v)*100)+'%' if v!='' else '—'
names=dict(combined='Motion + reference',weak='Weakest at 48',initial='Weakest at 0',steep='Steepest decline',reference='Highest reference',near='Nearest line',projected='Projected distance',pooled='Fixed position',angle_lookup='Earlier angle lookup')
status={'no_gap':'Rebound','first_gap':'Reconnection','unresolved':'Unresolved'}
forecast=key('forecasts','block');cases=key('branches');pairs=key('pairs','block');facts=key('outcomes')
locations={(r['code'],r['method']):r for r in read('locations') if r['mode']=='local97'}
summary={(r['arm'],r['method']):r for r in read('summary') if r['mode']=='local97'}
future={(r['code'],int(r['horizon'])):r for r in read('extension')} if (A/'extension.csv').is_file() else {}
profiles={c:[] for c in cases}
for r in read('profiles'):profiles[r['code']].append(float(r['loss']))
ink='#193d59';teal='#00766a';rust='#bb4a1a';dim='#536d80';violet='#864891';gold='#bd811b'
def svg(w,h,name):
    return f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" role="img" aria-label="{name}"><title>{name}</title>'
def txt(x,y,msg,color=dim,sz=12,anchor='middle',bold=400):
    return f'<text x="{x:.2f}" y="{y:.2f}" style="font-size:{sz}px;font-weight:{bold}" text-anchor="{anchor}" fill="{color}">{msg}</text>'
def line(x,y,x1,y1,color,width=1):
    return f'<path d="M{x:.2f} {y:.2f}L{x1:.2f} {y1:.2f}" fill="none" stroke="{color}" stroke-width="{width}"/>'
def xy(i,r):
    a=i*pi/120
    return 166+r*sin(a),165-r*cos(a)
def arc(i,r,k,width=7):
    a,b=xy(i-.5,r);x,y=xy(i+29.5,r)
    return f'<path d="M{a:.2f} {b:.2f} A{r} {r} 0 0 1 {x:.2f} {y:.2f}" fill="none" stroke="{k}" stroke-width="{width}"/>'
def ring(c,maxval):
    z=cases[c];v=profiles[c]
    if not v:return '<p>Late location unavailable.</p>'
    assert len(v)==240
    s=svg(332,330,'Late loss for '+c)
    s+='<circle cx="166" cy="165" r="121" stroke="#dedfe5" stroke-width="36" fill="none"/>'
    for i,y in enumerate(v):
        k=y/maxval
        clr='#%02x%02x%02x'%tuple(round(a+(b-a)*k) for a,b in zip((226,234,237),(175,59,13)))
        x0,y0=xy(i,99);x1,y1=xy(i,121)
        s+=f'<g><title>Label {i} · {fmt(y,5)} integrated loss</title>'+line(x0,y0,x1,y1,clr,3.4)+'</g>'
    s+=arc(int(z['weak']),87,violet)+arc(int(z['forecast']),95,teal)+arc(int(z['observed']),133,rust)
    s+=arc(int(z['initial']),78,'#2879b5',6)+arc(int(forecast[c[:2]]['angle_lookup']),70,'#9c6922',6)
    for t in (0,60,120,180):
        x,y=xy(t,150);s+=txt(x,y+4,t)
    if z['closest_label']!='':
        x,y=xy(int(z['closest_label']),123)
        s+=f'<circle cx="{x}" cy="{y}" r="4.9" fill="#142f4c" stroke="white" stroke-width="1.6"/>'
    a=locations[c,'combined']
    s+=txt(166,149,'Forecast overlap',dim,12)+txt(166,178,a['overlap']+' / 30',ink,23,'middle',710)
    s+=txt(166,200,'HIT' if a['hit']=='1' else 'MISS',teal if a['hit']=='1' else rust,12,'middle',720)
    return s+'</svg>'
def chart(b):
    f=svg(720,196,'Separation of ring and line, '+b)
    traces={}
    for k in 'UP':
        with (P/'raw'/(b+k+'_trace.csv')).open() as fd:
            rec=list(csv.DictReader(fd))
        traces[k]=[(float(v['t']),float(v['gap'])) for v in rec if v['gap'] and
            (not facts[b+k]['t_first'] or float(v['t'])<float(facts[b+k]['t_first']))]
    m=max(2,2*ceil(max(z[1] for points in traces.values() for z in points)/2))
    X=lambda t:45+648*(t-60)/80
    Y=lambda y:165-140*y/m
    f+=f'<rect x="{X(97)}" y="25" width="{X(100)-X(97)}" height="140" fill="#f9dfc9"/>'
    for v in (0,m/4,m/2,m*.75,m):
        f+=line(45,Y(v),693,Y(v),'#d3e2e8')+txt(35,Y(v)+4,f'{v:g}',anchor='end')
    for t in range(60,141,10):f+=txt(X(t),184,t)
    for k,color in [('U',ink),('P',rust)]:
        pts=traces[k];s=' '.join(f'{X(t):.2f},{Y(gap):.2f}' for t,gap in pts)
        dash=' stroke-dasharray="4 4"' if k=='P' else ''
        f+=f'<polyline points="{s}" stroke="{color}" stroke-width="{2.8 if k=="U" else 2}" fill="none"{dash}/>'
    return f+'</svg>'
def table(rows):
    text='<div class="wide"><table>'
    for i,row in enumerate(rows):
        tag='td' if i else 'th'
        text+=('<tr class="primary">' if i==1 else '<tr>')+''.join(f'<{tag}>{s}</{tag}>' for s in row)+'</tr>'
    return text+'</table></div>'
def legend(items):
    return '<div class="legend">'+''.join(f'<em><i style="background:{k}"></i>{n}</em>' for k,n in items)+'</div>'
def overview():
    n=len(pairs);sc=[pairs[b]['retention'] for b in pairs]
    f='<section class="card"><div class="headline">'
    for x,a in [(str(n),'starting fields'),(str(sc.count('retained')),'hits in both branches'),(str(sc.count('missed_both')),'misses in both'),(str(sc.count('lost')),'hits lost after pulses')]:
        f+=f'<span><b>{x}</b>{a}</span>'
    f+='</div><h2>How well did each early rule perform?</h2><p>Success requires at least 15 of 30 labels in common. Error is the median distance between arc starts along the ring, measured in labels.</p>'
    rows=[['Rule','Hits · undisturbed','Error','Hits · challenged','Error']]
    for k,name in names.items():
        z=[name]
        for arm in 'UP':
            y=summary[arm,k];z.extend([y['hits']+' / '+y['n'],fmt(y['median_error'])])
        rows.append(z)
    return f+table(rows)+'</section>'
def detail(b,opened):
    p=pairs[b];f=forecast[b];u=cases[b+'U'];d=cases[b+'P']
    head=status[u['verdict']]
    if u['verdict']!=d['verdict']:head+=' / '+status[d['verdict']]
    s='<details'+(' open' if opened else '')+'><summary>'+b+' &nbsp;·&nbsp; '+fmt(f['angle'],2)+'°<small>'+head+' through 140</small></summary><article>'
    a='projected approach' if f['predict_join']=='1' else 'highest reference'
    s+=f'<h2>Forecast at label {f["combined"]}</h2><p>The projected gap was {fmt(f["projected_gap"],2)}. The rule used the {a} to choose the arc. The weakest segment at time 48 began at label {f["weak"]}.</p>'
    s+=legend([(rust,'Largest late loss'),(teal,'Motion + field'),(violet,'Weakest at 48'),('#2879b5','Weakest at 0'),('#9c6922','Angle rule'),(ink,'Nearest point before a verified join')])
    m=max(profiles[b+'U']+profiles[b+'P']+[1e-14])
    s+='<div class="rings">'
    for k,label in [('U','Undisturbed'),('P','Challenged')]:
        z=cases[b+k]
        s+='<div><h3>'+label+'</h3>'+ring(b+k,m)+'<small>Observed start '+(z['observed'] or '—')+' · '+pc(z['peak_share'])+' of total deficit</small></div>'
    s+='</div><p class="note">The center compares the motion-and-field forecast with the observed arc. The shaded band shows where loss accumulated. Darker orange means greater loss, on a common scale within this pair. Labels wrap from 239 back to 0. The dot uses the closest point at the last reliable integer sample before reconnection.</p>'
    s+='<h2>Did the ring reconnect?</h2><p>Separation through time 140. Shading marks the late scoring interval. Each curve stops at the first verified join or at the end of sampling. Curves can lie almost exactly on top of one another.</p>'
    s+=legend([(ink,'Undisturbed'),(rust,'Challenged · dashed')])+chart(b)
    for a,label in [('U','Undisturbed'),('P','Challenged')]:
        z=facts[b+a]
        if z['verdict']=='first_gap':msg='The ring joined the line between '+fmt(z['t_before'])+' and '+fmt(z['t_first'])+'.'
        elif z['verdict']=='no_gap':msg='The ring remained distinct. Mean separation over 130–140 exceeded its minimum by '+fmt(z['rebound'],3)+'.'
        else:msg='The primary test was unresolved at 140.'
        if (b+a,180) in future:
            msg+=' In separate follow-up runs the tests at 160 and 180 gave '+status[future[b+a,160]['verdict']].lower()+' and '+status[future[b+a,180]['verdict']].lower()+', respectively.' 
        s+=f'<p><b>{label}.</b> {msg}</p>'
    s+='<h2>Compare alternative forecasts</h2><p>Capture is the loss in a predicted arc divided by the largest loss in any 30-label arc. A high capture and a miss can coexist when two regions weaken.</p>'
    rows=[['Rule','Start','Error · undisturbed','Capture','Error · challenged','Capture']]
    for k,name in names.items():
        y=[name,f[k]]
        for arm in 'UP':
            z=locations.get((b+arm,k))
            y.extend([z['error'],pc(z['capture'])] if z else ['—','—'])
        rows.append(y)
    return s+table(rows)+'</article></details>'
page=(P/'layout.html').read_text().replace('__OVERVIEW__',overview()).replace('__CASES__',''.join(detail(b,i==0) for i,b in enumerate(pairs)))
Path(sys.argv[1]).write_text(page)
