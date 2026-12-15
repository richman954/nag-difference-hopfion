"""Sensitivity only. Original strict adjudication remains primary."""
from summarize import *
def spells(n):
    frames=read(R/(n+'_trace.csv'))
    def joined(row):
        return int(row['agree']) and int(row['nopen'])==1 and int(row['nloops'])==0
    out=[];i=1
    while i<len(frames):
        if not joined(frames[i]):i+=1;continue
        j=i
        while j+1<len(frames) and joined(frames[j+1]):j+=1
        prev=frames[i-1];a=frames[i];b=frames[j]
        before=int(prev['agree']) and int(prev['nloops'])==1 and int(prev['nopen'])==1
        transfer=(float(a['open_length'])-float(prev['open_length']))/float(prev['length']) if before else 0.
        duration=round(float(b['t'])-float(a['t']),4)
        ok=before and transfer>=.5 and float(prev['gap'])<=2 and float(prev['wall'])>3 and duration>=1
        out.append(dict(key=n,start=a['t'],end=b['t'],duration=duration,gap_before=prev['gap'],transfer=transfer,
                  meets_local_criteria=int(ok),observed_to_horizon=int(j==len(frames)-1)))
        i=j+1
    return out
def show(out):
    events=[];sens=[]
    for r in read(out/'cases.csv'):
        e=spells(r['key'])
        events+=e
        first=next((v for v in e if v['meets_local_criteria']),None)
        if r['verdict']=='first_gap':assert first['start']==r['join']
        if r['verdict']=='no_gap':assert not e
        if not first:effect=r['effect'];shift=r['shift']
        else:
            effect,shift=classify_effect(outcome(r['case']),dict(outcome='first_gap',time=first['start']))
        sens.append(dict(stage=r['stage'],key=r['key'],strict=r['effect'],spells=len(e),
                         first_sustained=first['start'] if first else '',alternative_shift=shift,alternative=effect))
    write(out/'contacts.csv',events);write(out/'later_contact.csv',sens)
    print('Retained',sum(r['alternative']!=r['strict'] for r in sens),'alternative labels separately')
if __name__=='__main__':show(Path(sys.argv[1]) if len(sys.argv)>1 else S)
