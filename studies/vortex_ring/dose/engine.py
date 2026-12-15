from pathlib import Path
import numpy as np,os,hashlib,subprocess as sp,tempfile,sys,shutil,csv
P=Path(__file__).resolve().parent
def sha(file):return hashlib.sha256(Path(file).read_bytes()).hexdigest()
def build(rd):
 s=(P/'solver.cpp').read_text().replace('resume?60*sub:0','resume?resume*sub:0').replace('if(out && !(resume && tick==60*sub)){','if(out && !(resume==60 && tick==60*sub)){').replace('if(end==60){','if(end==60 || end==48){')
 t='''    if(getenv("CHECKPOINTS") && tick%(2*sub)==0 && tick>=48*sub && tick<=54*sub){
           ofstream ck(root+"/start"+to_string(tick/sub),ios::binary);
           ck.write((char*)ur.data(),n*sizeof(F));ck.write((char*)ui.data(),n*sizeof(F));if(!ck)return 15;
    }
    if (resume>=48 && end==60 && tick%2==0 && getenv("CROP")){
          int lo[3],hi[3];
          ifstream box(root+"/bounds"); for(int j=0;j<3;j++)box>>lo[j]>>hi[j];if(!box)return 13;
          std::ofstream buf(root+"/crop.bin",ios::binary|ios::app);
          for(F *v:{ur.data(),ui.data()})for(int k=lo[2];k<hi[2];k++)for(int j=lo[1];j<hi[1];j++)
            buf.write((char*)(v+k*s+j*pitch+1+lo[0]),sizeof(F)*(hi[0]-lo[0]));
          if(!buf)return 14;
    }
'''
 s=s.replace('    bool out=',t+'    bool out=')
 (rd/'variant.cpp').write_text(s)
 sp.run(['g++','-O3','-march=native','-mprefer-vector-width=512','-ffast-math','-fopenmp','-std=c++17','-DYSPAN=75',rd/'variant.cpp','-o',rd/'gp'],check=True)
def grid(c):return 5/11 if c.endswith('f') else .5
def write(path,rows):
 with path.open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
def read(path):
 with path.open() as f:return list(csv.DictReader(f))
def prepare_crop(d,h,z):
 r=z['xyz'][48:61]; o=np.array([-40.,-30.,-55.])
 lo=np.floor((r.min((0,1))-o-6.55)/h).astype(int);hi=1+np.ceil((r.max((0,1))-o+6.55)/h).astype(int)
 assert np.all(lo>=0) and np.all(hi<=1+np.rint(np.array([80.,75.,90.])/h))
 np.savetxt(d/'bounds',np.stack([lo,hi],1),fmt='%d')
