"""Plots from the synthetic measurements. No rendering enters the scoring."""
from trials import *
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from distance.coincident import values
import spatialcheck as sc

ink='#152f46';blue='#2874a0';red='#b64615';teal='#007568';gray='#667b8b'
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,
                     'axes.edgecolor':'#b6c4cb','text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,
                     'axes.titleweight':'bold','axes.titlelocation':'left'})
def save(fig,name):
    fig.savefig(out/(name+'.png'),dpi=175,facecolor='white',bbox_inches='tight',pad_inches=.09)
    plt.close(fig)

def patterns():
    loc=[x for x in read(out/'locations.csv') if x['threshold']=='0.5']
    loc=sorted(loc,key=lambda x:angles[x['code']])
    fig,(ax,bx)=plt.subplots(2,1,figsize=(10.6,6.4),gridspec_kw={'height_ratios':[1,.82],'hspace':.62})
    for j,x in enumerate(loc):
        ax.axhline(j,color='#dbe5ea',lw=.8,zorder=0)
        ax.scatter(int(x['original']),j,marker='|',s=135,c=gray,lw=2.8,label='Original' if not j else None)
        ax.scatter(int(x['observed']),j,marker='o',s=132,color='white',edgecolor=teal,lw=2,label='Next observed / neighbor' if not j else None)
        ax.scatter(int(x['weakest']),j,marker='D',s=24,c=red,label='Whole-ring forecast' if not j else None)
    ax.set(yticks=range(8),yticklabels=[str(angles[x['code']])+'°' for x in loc],ylim=(7.65,-.65),xlim=(0,240),xticks=np.arange(0,241,30))
    ax.set_xlabel('Start of a 30-label window around the ring at t = 48   ·   240 wraps to 0')
    ax.set_title('Where did the next decline occur?',pad=15)
    ax.legend(loc='lower right',bbox_to_anchor=(1,1.015),frameon=False,ncol=3,fontsize=9,columnspacing=1,handletextpad=.3)
    x=get('G49','early')
    logs=sc.from_arrays(x['xyz'][38:61],x['J'][38:61])
    loss,slope,_=values(logs,False)
    xx=np.arange(240)
    row=next(i for i in read(P/'distance'/'pairs.csv') if i['code']=='G49' and i['centered']=='0' and float(i['loss_pct'])==.5 and float(i['path_min'])==.25)
    t=int(row['separate_onset']);start=t-49
    minimum=loss[start:start+3].min(0)
    ok=(slope[start:start+3]<0).all(0)&(minimum>.5)
    bx.fill_between(xx,.5,minimum,where=ok,color='#f6d6c4',interpolate=True)
    bx.plot(xx,minimum,c=ink,lw=1.8)
    bx.axhline(.5,c=gray,lw=1,ls='--')
    pts=[int(row['separate_i']),int(row['separate_j'])]
    bx.scatter(pts,minimum[pts],s=48,color=red,zorder=3)
    bx.text(237,.6,'0.5% cutoff',color=gray,ha='right',va='bottom',size=9)
    bx.set(xlim=(0,240),xticks=np.arange(0,241,30),xlabel='Window start around the ring',ylabel='Smallest loss of J (%)')
    bx.set_title('At −49°, two weakening regions had healthier arcs between them at t = 56–58',pad=10)
    save(fig,'locations')

def pulses():
    fig,axes=plt.subplots(2,2,figsize=(10.2,5.8),sharex=True,sharey='row')
    d=read(out/'series.csv')
    for j,b in enumerate(['G63','G59']):
        for i,ax in enumerate(axes[:,j]):
            ax.axvspan(48,56,fc='#f1f5f7')
            ax.axhline(0,c='#8395a0',lw=.8)
            ax.axvline(60,c=gray,ls=':',lw=1.2)
            ax.set_xlim(48,68);ax.set_xticks([48,52,56,60,64,68])
            for k,name,color,ls in [('U','Unforced',ink,'-'),('A','Distant',blue,'--'),('T','Targeted',red,'-')]:
                rows=[v for v in d if v['code']==b+k]
                x=np.array([float(v['t']) for v in rows])
                y=np.array([float(v['moving'])*1000 if not i else float(v['J_change']) for v in rows])
                ax.plot(x,y,c=color,lw=1.7,ls=ls,label=name)
                if k=='T' and not i:ax.fill_between(x,0,y,where=y>0,interpolate=True,color='#f0c5b4')
            if not j:ax.set_ylabel('Signed inflow × 1,000' if not i else 'J vs unforced (%)')
            if i:ax.set_xlabel('Simulation time')
            else:ax.set_title('Starting angle  '+str(angles[b])+'°',pad=8)
    fig.legend(*axes[0,0].get_legend_handles_labels(),loc='upper center',bbox_to_anchor=(.5,1.005),frameon=False,ncol=3)
    fig.subplots_adjust(wspace=.12,hspace=.2)
    save(fig,'transport')
if __name__=='__main__':
    patterns();pulses()
