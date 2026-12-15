"""Exploratory channel comparisons motivated by the primary results."""
from compare import *
import sys
def main(path):
    info,features,fam,sector,ref,y,_=load_data(False)
    a,b,inner,outer,z=features
    near=a[:,:,0].argmin(1)
    rows=[]
    b=join(a,b); core=join(b,inner[:,:,:2])
    ci=join(b,inner)
    c=join(ci,outer)
    Xs={'B':b,'B+core':core,'Cinner':ci,'C':c,'core+outer':join(core,outer)}
    for i,name in enumerate(('density','current','phase')):
        Xs['inner+'+name]=join(ci,outer[:,:,i:i+1])
        Xs['omit_outer_'+name]=np.delete(c,ci.shape[2]+i,axis=2)
    for k,x in Xs.items():
        pred=predict(x,near,y,fam,sector,ref)
        v=losses(pred,y)
        pieces=[]
        for s in [-1,0,1,2,3]:
            keep=(sector==s) if s>=0 else ~ref
            pieces.append(np.nanmean(familymeans(v,fam,keep)[1][:,2]))
        rows.append(dict(setting=k,combined=pieces[0],**{'sector'+str(i):u for i,u in enumerate(pieces[1:])}))
    table(path/'tubes.csv',rows)
if __name__=='__main__':main(Path(sys.argv[1]))
