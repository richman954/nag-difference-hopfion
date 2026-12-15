"""Optional live console summary after all field extraction and decisions."""
from score import *
def show(c):
    tab={k:[] for k in ('outcomes','branches','profiles','locations')}
    row=next(a for a in read(results/'forecasts.csv') if a['block']==c[:2])
    evaluate(c,row,tab)
    x=tab['branches'][0]
    print('Preview',c,x['verdict'],'pred',x['forecast'],'seen',x['observed'],'closest',x['closest_label'],'absolute',next((v['observed'] for v in tab['locations'] if v['mode']=='absolute'),''),flush=True)
if __name__=='__main__':
    for c in sys.argv[1:]:show(c)
