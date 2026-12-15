"""Prospective ring forecasts. Import no simulation outcome or late reader."""
from setup import *
idx=(np.arange(240)[:,None]+np.arange(30))%240
def windows(y):return np.asarray(y)[idx].mean(1)
def features(x,J,sep):
    if x.shape!=(49,240,3) or J.shape!=sep.shape or J.shape!=(49,240):
        raise ValueError("Require exactly the history through 48")
    if not (np.isfinite(x).all() and np.min(J)>0 and np.min(sep)>0):raise ValueError("Invalid observations")
    labels=tracking.track(x,48)
    z=tracking.sample(np.log(J),labels)
    velocity=(np.arange(-5,6)@x[38:49].mean(1))/110
    predicted=x[48]+50*velocity
    radial=np.linalg.norm(predicted[:,:2],axis=1)
    slopes=(np.arange(-5,6)@z[38:])/110
    scores=dict(weak=-windows(z[-1]),initial=-windows(z[0]),steep=-windows(slopes),
        reference=windows(z[-3:].mean(0)),near=-windows(sep[-1]),projected=-windows(radial))
    closing=bool(radial.min()<=6.)
    scores['combined']=scores['projected' if closing else 'reference']
    result={k:int(np.argmax(u)) for k,u in scores.items()}
    decline=windows(slopes)<0
    result['weak_declining']=int(np.argmax(np.where(decline,scores['weak'],-np.inf))) if decline.any() else result['weak']
    return result,velocity,float(radial.min()),scores
def prediction(b,z):
    assert np.array_equal(z['t'],np.arange(49))
    x=z['xyz'];f,v,gap,scores=features(x,z['J'],z['sep'])
    # Select an external center upstream of the predicted segment.
    mid=np.mean(x[48,idx[f['combined'],14:16]],axis=0)
    center=mid-7.8*v/np.linalg.norm(v)
    margin=min(np.linalg.norm(np.vstack([x[48],z['line48']])-center,axis=1))-2.6
    wall=np.min(np.minimum(center-eg.origin,eg.origin+[80,75,90]-center))
    assert margin>4 and wall>3.5,(b,center,margin,wall)
    angle=designs[b]['angle']
    guess=dict(block=b,**designs[b],**f,pooled=202,angle_lookup=180 if angle<=-61 else 223,
        projected_gap=gap,predict_join=int(gap<=6),angle_join=int(angle>-61),
        cx=center[0],cy=center[1],cz=center[2],clearance=margin,wall=wall,state48=str(z['state48']))
    return guess,scores
def allrows(partial=False):
    guesses=[];maps=[]
    for b in blocks:
        file=data/(b+'_early.npz')
        if partial and not file.exists():continue
        with np.load(file) as z:row,s=prediction(b,z)
        guesses.append(row)
        maps.extend(dict(block=b,start=i,**{k:v[i] for k,v in s.items()}) for i in range(240))
        print(b,round(row['projected_gap'],2),'combined, weak, near, reference',*[row[k] for k in ('combined','weak','near','reference')],round(row['clearance'],2))
    return guesses,maps
if __name__=='__main__':
    q,v=allrows('--partial' in sys.argv)
    if '--partial' not in sys.argv:
        dest=P/'tables';dest.mkdir(exist_ok=True)
        write(dest/'forecasts.csv',q);write(dest/'risk.csv',v)
