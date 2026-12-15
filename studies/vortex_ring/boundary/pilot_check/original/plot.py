"""Optional figure from the archived early and late readings (Matplotlib 3.10.8)."""
from pathlib import Path
import csv
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
import matplotlib.lines as mlines
from matplotlib.ticker import MaxNLocator

root=Path(__file__).resolve().parent
def read(name):
    with (root/'records'/(name+'.csv')).open() as f:return list(csv.DictReader(f))
teal='#047665';navy='#142f49';rust='#ba501c';muted='#48657a';line='#d8e3e9'
plt.rcParams.update({'font.size':10,'text.color':navy,'axes.labelcolor':muted,
                    'xtick.color':muted,'ytick.color':muted,'axes.spines.top':False,
                    'axes.spines.right':False,'axes.spines.left':False,'axes.edgecolor':line})
fig=plt.figure(figsize=(11.8,5.95))
fig.text(.05,.928,'The weakest arc rebounded. The lowest late log J was elsewhere.',weight='bold',size=17)
fig.text(.05,.862,'Four starting geometries  /  two initial phase profiles each  /  dimensionless simulations',color=muted,size=11)
a,b=fig.subplots(1,2,gridspec_kw={'width_ratios':[1,1.13]})
fig.subplots_adjust(left=.085,right=.965,top=.72,bottom=.26,wspace=.34)
for ax,head in zip([a,b],['Initially weakest arc in geometry 2','Location of lowest mean log J at times 97–100']):
    ax.set_title(head,loc='left',weight='bold',pad=17,size=11.2)
color={'p':teal,'m':rust}
curves=read('curves')
for k in 'pm':
    y=[float(x['weak_arc_logJ']) for x in curves if x['case']=='2'+k]
    a.plot(range(49),[j-y[0] for j in y],color=color[k],lw=2,ls='-' if k=='p' else '--')
    z=y.index(min(y))
    a.plot(z,y[z]-y[0],'o',ms=6,color=color[k])
a.grid(axis='y',color=line)
a.axhline(0,color=muted,lw=1)
a.set(xlim=(-.6,49),ylim=(-.11,.245),xticks=[0,8,16,24,32,40,48],xlabel='Time',ylabel='Change in mean log J from time zero')
a.yaxis.set_major_locator(MaxNLocator(5))
b.set_yticks(range(4),['1','2','3','4'])
b.set(ylim=(3.52,-.65),xlim=(85,242),xticks=[90,120,150,180,210,240],xlabel='Arc start on the ring (240 wraps to 0)',ylabel='Geometry')
b.grid(axis='y',color=line)
for x in [106,225]:b.axvline(x,ls=':',lw=1.6,color=muted)
for i in range(1,5):
    for k,dy in [('p',-.13),('m',.13)]:
        x=int(read(str(i)+k+'140')[0]['peak'])
        b.scatter(x,i-1+dy,s=48,marker='o' if k=='p' else 's',color=color[k],zorder=5)
        b.text(x-3,i-1+dy,str(x),ha='right',va='center',size=8.5,color=color[k])
b.text(106,-.47,'Initial 106',ha='center',size=8.8,bbox=dict(fc='white',ec='none',pad=1))
b.text(225,-.47,'Nearest 225',ha='center',size=8.8,bbox=dict(fc='white',ec='none',pad=1))
fig.legend(handles=[mlines.Line2D([],[],color=teal,marker='o',label='Positive phase curvature'),
                    mlines.Line2D([],[],color=rust,marker='s',ls='--',label='Negative phase curvature')],ncol=2,frameon=False,loc='lower left',bbox_to_anchor=(.048,.086))
fig.text(.055,.052,'The nearest arc at time 48 had the same start in all eight runs. Its six hits are also reproduced by always guessing 225.',size=10,color=muted)
fig.savefig(root/'pilot.png',dpi=155,facecolor='white')
