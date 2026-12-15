"""Build the archived GP stepper with a higher polynomial limit for the last mesh."""
from engine import *
import earlygrid as eg
import energy,tracking
rd=Path(os.environ.get('SPLIT_TEMP','/dev/shm/split_gp'))
data=P/'data'
def mesh(b):return 5/int(b[1:3])
def angle(b):return -int(b[3:5])
def orient(b):
 a=np.deg2rad(angle(b));eg.n=np.array([-np.sin(a),np.cos(a),0]);eg.axes=np.stack([eg.n,[0,0,1]])
def compile():
 rd.mkdir(exist_ok=True,parents=True)
 s=(P/'solver.cpp').read_text().replace('omega>1.6','omega>1.74').replace('resume?60*sub:0','resume?resume*sub:0').replace('if(end==60){','if(end==48 || end<=56 || end==80){')
 s=s.replace('for(int k=0;k<nz;k++)for(int j=0;j<ny;j++)for(int i=0;i<nx;i++){','if(!resume)for(int k=0;k<nz;k++)for(int j=0;j<ny;j++)for(int i=0;i<nx;i++){')
 s=s.replace('tick<=60*sub?.76:.70','tick<=80*sub?.82:.70')
 s=s.replace('if(out && !(resume && tick==60*sub)){','if(out && !(resume && tick==resume*sub)){')
 s=s.replace('    bool out=', '''    if (resume>=48 && resume<60 && tick<=60*sub && tick%(sub/5)==0 && (tick!=end*sub || end>=60) && getenv("CROP")){
          int lo[3],hi[3];
          ifstream box(root+"/bounds"); for(int j=0;j<3;j++)box>>lo[j]>>hi[j];if(!box)return 13;
          std::ofstream buf(root+"/crop.bin",ios::binary|ios::app);
          for(F *v:{ur.data(),ui.data()})for(int k=lo[2];k<hi[2];k++)for(int j=lo[1];j<hi[1];j++)
            buf.write((char*)(v+k*s+j*pitch+1+lo[0]),sizeof(F)*(hi[0]-lo[0]));
          if(!buf)return 14;
    }
    bool out=''')
 (rd/'variant.cpp').write_text(s)
 sp.run(['g++','-O3','-march=native','-mprefer-vector-width=512','-ffast-math','-fopenmp','-std=c++17','-DYSPAN=75',rd/'variant.cpp','-o',rd/'gp'],check=True)
def launch(d,b,start,stop,crop=False):
 args=[rd/'gp',d,angle(b),mesh(b),15 if mesh(b)<.45 else 10,stop,10,-20,0,8,0,0,0,0,0,0,0,0,0,1,start]
 env=dict(os.environ)
 if crop:env['CROP']='1'
 sp.run(list(map(str,args)),check=True,env=env)
def prefix(b):
 d=rd/b;d.mkdir(exist_ok=True)
 if not (d/'input48').exists():
    launch(d,b,0,48);(d/'state.bin').rename(d/'input48')
 print(b,sha(d/'input48'),flush=True)
if __name__=='__main__':
 for b in sys.argv[1:]:
    if b=='build':compile()
    else:prefix(b)
