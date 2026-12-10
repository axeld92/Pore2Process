// Freely moving air bubbles. Air and water satisfy the variable-density
// Navier--Stokes equations; the interface is advected by geometric VOF.
#if !CASE3D
#include "axi.h"
#endif
#include "navier-stokes/centered.h"
#define mu(f) (1./(clamp(f,0.,1.)*(1./mu1-1./mu2)+1./mu2))
#include "two-phase.h"
#include "navier-stokes/conserving.h"
#include "tension.h"
#if !CASE3D
#include "reduced.h"
#endif

int lvl=5, nb=1;
double width=4., tend=4., interval=.125, fsave=1., gravOn=1., rwater=993.3;
double diam=.00166811966979271, nuw=6.96e-7, surface=.07005, rair=1.138, muair=1.90e-5;
double start[4][4], radii_scale=1.,target=0.,initial=0.,tunit,vunit;
double centres[4][3]; FILE *hist;
double pd(double a){return a-width*nearbyint(a/width);}
double implicit_shape(double X,double Y,double Z){
  double dmin=1e10;
  for (int k=0;k<nb;k++){
    double dx=X-start[k][0],dy=Y-start[k][1],dz=Z-start[k][2];
#if CASE3D
    dx=pd(dx);dy=pd(dy);dz=pd(dz);
#endif
    dmin=fmin(dmin,sqrt(dx*dx+dy*dy+dz*dz)-radii_scale*start[k][3]);
  }return dmin;
}
int main(int argc,char **argv){
  if(argc!=2)return 2;
  FILE *in=fopen(argv[1],"r");if(!in)return 2;
  if(fscanf(in,"%d %d %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf",&lvl,&nb,&width,&tend,&interval,&fsave,
            &gravOn,&diam,&rwater,&nuw,&surface,&rair,&muair)!=13 || nb<1 || nb>4)return 2;
  for(int k=0;k<nb;k++){
    if(fscanf(in,"%lf %lf %lf %lf",&start[k][0],&start[k][1],&start[k][2],&start[k][3])!=4)return 2;
    for(int j=0;j<3;j++)centres[k][j]=start[k][j];
    target+=4.*pi/3*cube(start[k][3]);
  }
  fclose(in);size(width);origin(0,0,0);tunit=sqrt(diam/9.80665);vunit=diam/tunit;
  rho1=1.;rho2=rair/rwater;mu1=nuw/(diam*vunit);mu2=muair/(rwater*diam*vunit);
  f.sigma=surface/(rwater*9.80665*sq(diam));
  TOLERANCE=1.e-5;CFL=.4;NITERMAX=120;
#if CASE3D
  periodic(right);periodic(top);periodic(front);init_grid(1<<lvl);
#else
  G.x=-gravOn;Z.x=start[0][0];init_grid(32);
#endif
  hist=fopen("history.dat","w");
  fprintf(hist,"time_star t_s id gas_d3 cx cy cz speed_m_s aspect_transverse_axial liquid_w_m_s peak_wake_m_s area_d2 mg_residual\n");
  run();fclose(hist);
}
event init(t=0){
#if !CASE3D
  refine((sq(x-start[0][0])+sq(y)<sq(1.2)) && level<lvl);
#endif
  // Correct the initial geometric quadrature at fixed box size. This
  // ensures the two configurations have the same physical gas inventory.
  double lo=.96,hi=1.06;
  for(int j=0;j<22;j++){
    radii_scale=.5*(lo+hi);
    fraction(f,implicit_shape(x,y,z));
    double v=0.;foreach(reduction(+:v))v+=(1.-f[])*dv();
#if !CASE3D
    v*=2*pi;
#endif
    if(v<target)lo=radii_scale;else hi=radii_scale;initial=v;
  }
  fprintf(stderr,"V0/D^3 %.10g target %.10g radius factor %.7f\n",initial,target,radii_scale);
}
#if CASE3D
event acceleration(i++){
  // Remove the domain mean hydrostatic pressure gradient. The net
  // force in this periodic box vanishes and buoyancy is preserved.
  double meanrho=rho1+(rho2-rho1)*initial/cube(width);
  face vector av=a;
  foreach_face(x)av.x[]+=gravOn*(-1.+meanrho*alpha.x[]/fm.x[]);
}
#else
event adapt(i++) {
  adapt_wavelet((scalar *){f,u},(double[]){.003,.035,.035},lvl,5);
}
#endif
event measure(t=0;t<=tend+1e-9;t+=interval){
  double lw=0.,lv=0.;foreach(reduction(+:lw) reduction(+:lv)){lw+=dv()*f[]*u.x[];lv+=dv()*f[];}
  for(int k=0;k<nb;k++){
    double vol=0.,mx=0.,my=0.,mz=0.,xx=0.,yy=0.,zz=0.,wv=0.,area=0.,wake=-1e10;
    double X=centres[k][0],Y=centres[k][1],Zc=centres[k][2];
    foreach(reduction(+:vol) reduction(+:mx) reduction(+:my) reduction(+:mz) reduction(+:xx) reduction(+:yy) reduction(+:zz) reduction(+:wv) reduction(+:area) reduction(max:wake)){
      double dx=x-X,dy=y-Y,dz=z-Zc;
#if CASE3D
      dx=pd(dx);dy=pd(dy);dz=pd(dz);
#else
      dz=0.;
#endif
      int closest=1;
#if CASE3D
      for(int h=0;h<nb;h++)if(h!=k && sq(pd(x-centres[h][0]))+sq(pd(y-centres[h][1]))+sq(pd(z-centres[h][2])) < sq(dx)+sq(dy)+sq(dz))closest=0;
#endif
      if(closest){
        double v=dv()*(1.-f[]);vol+=v;mx+=dx*v;my+=dy*v;mz+=dz*v;
        xx+=dx*dx*v;yy+=dy*dy*v;zz+=dz*dz*v;wv+=v*u.x[];
        if(f[]>1e-6 && f[]<1.-1e-6){coord n=interface_normal(point,f),q;
          double b=plane_alpha(f[],n),ar=plane_area_center(n,b,&q);
#if CASE3D
          area+=ar*sq(Delta);
#else
          area+=ar*Delta*2*pi*(y+q.y*Delta);
#endif
        }
        if(dx<-.6 && dx>-1.3 && sq(dy)+sq(dz)<.25 && f[]>.99)wake=fmax(wake,u.x[]);
      }
    }
    if(!(vol>0))return 1;
    xx=xx/vol-sq(mx/vol);
#if CASE3D
    yy=yy/vol-sq(my/vol);zz=zz/vol-sq(mz/vol);double aspect=sqrt((yy+zz)/(2*xx));
    centres[k][1]+=my/vol;centres[k][2]+=mz/vol;
#else
    double aspect=sqrt(yy/(2*vol*xx));
#endif
    centres[k][0]+=mx/vol;
    wv/=vol;
#if !CASE3D
    vol*=2*pi;
#endif
    fprintf(hist,"%.9g %.9g %d %.10g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.8g\n",
       t,t*tunit,k,vol,centres[k][0],centres[k][1],centres[k][2],(wv-lw/lv)*vunit,aspect,lw/lv*vunit,
       wake<-1e8?0.:(wake-lw/lv)*vunit,area,mgp.resa);
  }fflush(hist);
}
#if CASE3D
event snapshots(t=0;t<=tend+1e-9;t+=fsave){
  int n=1<<lvl;float *out=calloc((size_t)4*n*n*n,sizeof(float));
  foreach(){
    int i=clamp((int)(x/width*n),0,n-1),j=clamp((int)(y/width*n),0,n-1),k=clamp((int)(z/width*n),0,n-1);
    int pos=4*((i*n+j)*n+k);out[pos]=f[];out[pos+1]=u.x[];out[pos+2]=u.y[];out[pos+3]=u.z[];
  }
  char nm[64];sprintf(nm,"frame_%04d.f32",(int)round(t/fsave));FILE *fo=fopen(nm,"wb");
  if(!fo || fwrite(out,sizeof(float),(size_t)4*n*n*n,fo)!=(size_t)4*n*n*n)exit(3);
  fclose(fo);free(out);
}
#endif
event stop(t=tend){return 1;}
