// Independent nondimensional GP solver. Centered seven-point stencil, even ghost cells,
// symmetric potential/kinetic splitting. Kinetic exponential evaluated as a polynomial.
// Usage: ./gp folder sigma_deg gridstep steps_per_unit end order xc yc R A X Y Z XZ pulse cx cy cz width resume weaken
#include <cmath>
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <string>
#include <fstream>
#include <numeric>
#include <cstdint>
#include <iostream>
#include <iomanip>
#include <omp.h>
using namespace std;
#ifndef YSPAN
#define YSPAN 80
#endif
#ifdef USE_DOUBLE
using F=double;
#else
using F=float;
#endif
struct Sample { int32_t idx; float real,imag; };
double p(double w){
  const double a=.34010790700196714760;
  const double b=(2304*a*a*a+656*a*a-421*a-28)/(7680*a*a-1680*a-330);
  const double a2=a*(b-.25);
  const double b2=((737280*a*a*a+209920*a*a-134720*a-8960)*b-364544*a*a*a+70144*a*a+18256*a+393)/(2457600*a*a-537600*a-105600);
  const double a3=a*(192*b2-48*b+16*a+5)/192;
  const double b3=((61440*a-9600)*b2+(-30720*a*a+640*a+560)*b+8448*a*a-1056*a-21)/(368640*a-92160);
  const double a4=(4608*a*b3-1152*a*b2+(384*a*a+120*a)*b-128*a*a-7*a)/4608;
  return (a+w*(a2+w*(a3+w*a4)))/(1+w*(b+w*(b2+w*(b3+w*a4))));
}
int main(int argc,char**argv){
 if(argc!=24)return 2;
 const string root=argv[1];
 const double rad=atof(argv[9]),amp=atof(argv[10]);
 const double f2=atof(argv[11]),g2=atof(argv[12]),z2=atof(argv[13]),xz=atof(argv[14]);
 const int resume=atoi(argv[20]);
 const double pulse=atof(argv[15]),cx=atof(argv[16]),cy=atof(argv[17]),cz=atof(argv[18]),width=atof(argv[19]);
 const double x0=atof(argv[7]),y0=atof(argv[8]);
 const double ang=atof(argv[2])*M_PI/180,h=atof(argv[3]);int sub=atoi(argv[4]),end=atoi(argv[5]),order=atoi(argv[6]);
 const double dt=1./sub, scale=dt/(2*h*h),omega=6*scale;
 int cells=round(80/h),pad=round(atoi(argv[22])/h),extra=round(atoi(argv[23])/h);
 int ny=cells+1+2*pad,nz=ny,nx=ny+extra;
 if(order<3||order>30||sub<1||omega>1.6||abs(cells*h-80)>1.e-6||abs(pad*h-atoi(argv[22]))>1.e-6||abs(extra*h-atoi(argv[23]))>1.e-6)return 3;
 int pitch=(nx+2+15)/16*16,s=pitch*ny,n=nz*s;
 vector<F> ur(n),ui(n),ar(n),ai(n),br(n),bi(n);
 // psi ring phase equals Arg(R-radial + i axial); line varies with transverse angle.
 double weaken=atof(argv[21]);
 if(!resume)for(int k=0;k<nz;k++)for(int j=0;j<ny;j++)for(int i=0;i<nx;i++){
    double x=(i-pad)*h-40,y=(j-pad)*h-30,z=(k-pad)*h-55;
    // New parameter meanings: ang = sector, cx,cy = axial and radial offsets,
    // cz = ring height, width = position of weak site in radians.
    double u=x-x0,v=y-y0,w=z-cz;
    double X=u-cx,Y=v*cos(ang)+w*sin(ang)-cy;
    double a=rad-sqrt(v*v+w*w);
    double q=sqrt(p(X*X+Y*Y)*p(a*a+u*u));int l=k*s+j*pitch+i+1;
    {
      double zeta=amp*cos(M_PI*(x+40)/80.)*cos(M_PI*(y+30)/80.);
      zeta+=f2*cos(2*M_PI*(x+40)/80.)+g2*cos(2*M_PI*(y+30)/80.)+z2*cos(2*M_PI*(z+55)/80.)+xz*cos(M_PI*(x+40)/80.)*cos(2*M_PI*(z+55)/80.);
      double d2=a*a+u*u, t=max(0.,1.-d2/36.);
      double dy=v-rad*cos(width), dz=w-rad*sin(width);
      double env=t*t*t*t*exp(-(dy*dy+dz*dz)/32.);
      q*=1.-weaken*env;
      zeta+=.5*pulse*d2*env;
      double cr=q*(X*a+Y*u),ci=q*(X*u-Y*a);
      ur[l]=cr*cos(zeta)-ci*sin(zeta);
      ui[l]=cr*sin(zeta)+ci*cos(zeta);
    }
 }
 // Chebyshev coefficients of exp(i omega x), converted to powers of i*S; S sums six neighbors.
 vector<double> coef(order+1),pre(order+1),cur(order+1),next(order+1);
 pre[0]=1;cur[1]=1./6;coef[0]=cyl_bessel_j(0.,omega);
 for(int k=1;k<=order;k++){
  for(int j=0;j<=order;j++)coef[j]+=2*cyl_bessel_j(double(k),omega)*cur[j];
  for(int j=0;j<=order;j++)next[j]=pre[j]+(j?cur[j-1]/3:0);
  pre.swap(cur);cur.swap(next);
 }
 double err=0;
 for(int i=-10000;i<=10000;i++){
   double x=i*.0006,r=coef[order],im=0;
   for(int k=order-1;k>=0;k--){double u=r;r=coef[k]-im*x;im=u*x;}
   err=max(err,hypot(r-cos(scale*x),im-sin(scale*x)));
 }
 if(err>2.e-7)return 4;
 cerr<<nx<<" "<<ny<<" "<<nz<<", polynomial error "<<err<<", threads "<<omp_get_max_threads()<<"\n";
 string state=root+"/state.bin";
 if(resume){
   ifstream f(state,ios::binary);f.read((char*)ur.data(),n*sizeof(F));f.read((char*)ui.data(),n*sizeof(F));if(!f)return 11;
 }
 ofstream stats(root+(resume>0?"/late.csv":"/diagnostics.csv")); stats<<"t,mass,energy,voxels,elapsed_s\n";
 ofstream gauge(root+"/gauges.csv");
 gauge<<"t,x,y,z,rho,jx,energy_flux,minrho,n"<<endl;
 gauge<<setprecision(11);
 double start=omp_get_wtime();
 // Kinetic phase shift -omega commutes with the potential flow and is folded into the first half step.
 // Snapshots use the post-Strang state, before the next step. Direct phasor multiplication.
 for(int tick=(resume>0?resume*sub:0);tick<=end*sub;tick++){
    bool out= tick==0 || (tick>=104*sub && (tick*5)%sub==0);
    if(resume<0 && (tick*5)%sub==0){
       int yc=round((40+10*cos(ang))/h)+pad,zc=round((40+10*sin(ang))/h)+pad;
       int cut=floor(3./h);
       for(int xp=10;xp<40+atoi(argv[22])+atoi(argv[23]);xp+=5){
         int ix=round((xp+40)/h)+pad;
         double rho=0,J=0,Q=0,low=10;int cnt=0;
         for(int k=zc-cut;k<=zc+cut;k++)for(int j=yc-cut;j<=yc+cut;j++){
           int l=k*s+j*pitch+1+ix;
           double u=ur[l],v=ui[l],den=u*u+v*v;
           double ux=(double(ur[l+1])-ur[l-1])/(2*h),vx=(double(ui[l+1])-ui[l-1])/(2*h);
           auto lap=[&](const vector<F>& w){return (double(w[l-1])+w[l+1]+w[l-pitch]+w[l+pitch]+w[l-s]+w[l+s]-6.*w[l])/(h*h);};
           double ut=-.5*(lap(ui)+(1-den)*v),vt=.5*(lap(ur)+(1-den)*u);
           rho+=den;J+=u*vx-v*ux;Q-=ut*ux+vt*vx;low=min(low,den);cnt++;
         }
         gauge<<double(tick)/sub<<","<<xp<<","<<(yc-pad)*h-30<<","<<(zc-pad)*h-55<<","<<rho/cnt<<","<<J/cnt<<","<<Q/cnt<<","<<low<<","<<cnt<<"\n";
       }
    }
    if((out || tick%(10*sub)==0) && !(resume>0 && tick==resume*sub)){
        vector<Sample> vox;double mass=0,E=0;
        for(int k=0;k<nz;k++)for(int j=0;j<ny;j++){
         int l=k*s+j*pitch+1;
         double w=(k==0||k==nz-1?.5:1)*(j==0||j==ny-1?.5:1);
         for(int i=0;i<nx;i++,l++){
          double r=ur[l],b=ui[l],v=r*r+b*b,ww=(i==0||i==nx-1?.5:1)*w;
          if(out && v<(tick<=100*sub&&tick%sub==0?.88:.70))vox.push_back({(k*ny+j)*nx+i,(float)r,(float)b});
          if(tick%(10*sub)==0 || tick==end*sub){
           mass+=v*ww;
           auto norm=[&](int t){return (r-ur[l+t])*(r-ur[l+t])+(b-ui[l+t])*(b-ui[l+t]);};
           double en=0;
           if(i+1<nx)en+=norm(1)*(i==0?2:1);
           if(j+1<ny)en+=norm(pitch)*(j==0?2:1);
           if(k+1<nz)en+=norm(s)*(k==0?2:1);
           E+=ww*(en/(2*h*h)+.25*(1-v)*(1-v));
          }
         }
        }
        char tag[80];snprintf(tag,sizeof(tag),"/%05d.bin",int(round(tick*10./sub)));
        ofstream f(root+tag,ios::binary); f.write((char*)vox.data(),vox.size()*sizeof(Sample));if(!f)return 7;
        stats<<setprecision(14)<<tick*dt<<","<<mass*h*h*h<<","<<E*h*h*h<<","<<vox.size()<<","<<setprecision(6)<<omp_get_wtime()-start<<endl;
    }
    if(resume<0 && tick==104*sub){
       ofstream f(root+"/at104.bin",ios::binary);
       f.write((char*)ur.data(),n*sizeof(F));f.write((char*)ui.data(),n*sizeof(F));if(!f)return 12;
    }
    if(tick==end*sub)break;
    F *r=ar.data(),*b=ai.data(),*R=br.data(),*B=bi.data();
    F phase=omega;
    #pragma omp parallel firstprivate(r,b,R,B)
    {
     #pragma omp for schedule(static)
     for(int j=0;j<ny*nz;j++){
        int l=j*pitch;
        #pragma omp simd
        for(int i=l+1;i<l+1+nx;i++){
         F x=ur[i],y=ui[i],a=F(dt*.25)*(1-x*x-y*y)-phase;
         F cs=cos(a),sn=sin(a);
         F u=x*cs-y*sn,v=x*sn+y*cs;
         ur[i]=u;ui[i]=v;
         r[i]=u*F(coef[order]);b[i]=v*F(coef[order]);
        }
     }
     for(int m=order-1;m>=0;m--){
       F a=coef[m];
       #pragma omp for schedule(static)
       for(int j=0;j<ny*nz;j++){
         int l=j*pitch;
         int up=(j%ny==ny-1?-pitch:pitch),dn=(j%ny==0?pitch:-pitch),front=(j>=ny*(nz-1)?-s:s),back=(j<ny?s:-s);
         // set x ghost cells. Other threads only use inner x columns for y and z.
         r[l]=r[l+2];r[l+nx+1]=r[l+nx-1];b[l]=b[l+2];b[l+nx+1]=b[l+nx-1];
         #pragma omp simd
         for(int i=l+1;i<l+1+nx;i++){
          R[i]=a*ur[i]-((b[i-1]+b[i+1])+(b[i+up]+b[i+dn])+(b[i+front]+b[i+back]));
          B[i]=a*ui[i]+((r[i-1]+r[i+1])+(r[i+up]+r[i+dn])+(r[i+front]+r[i+back]));
         }
       }
       swap(r,R);swap(b,B);
     }
     #pragma omp for schedule(static)
     for(int l=0;l<ny*nz;l++){
       #pragma omp simd
       for(int i=l*pitch+1;i<l*pitch+nx+1;i++){
        F x=r[i],y=b[i],a=F(dt*.25)*(1-x*x-y*y);
        F cs=cos(a),sn=sin(a);ur[i]=x*cs-y*sn;ui[i]=x*sn+y*cs;
       }
     }
    }
 }
 if(end<=56){ofstream f(state,ios::binary);f.write((char*)ur.data(),n*sizeof(F));f.write((char*)ui.data(),n*sizeof(F));if(!f)return 12;}
}
