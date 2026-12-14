from tracking import track,sample,np
def select(a,t=48,n=30):
    x=a['xyz'][t-10:t+1]
    z=sample(np.log(a['J'][t-10:t+1]),track(x,10))
    ind=(np.arange(240)[:,None]+np.arange(n))%240
    u=z[:,ind].mean(-1)
    m=np.arange(-5,6)@u/110
    assert m.min()<0
    k=int(np.argmin(np.where(m<0,u[-1],np.inf)))
    return k,m[k],int((m<0).sum())
