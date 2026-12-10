// SPDX-License-Identifier: GPL-2.0-or-later
// Time-dependent liquid oxygen transport on freely moving 3D gas interfaces.
#include <olb.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <random>
#include <vector>
#include <omp.h>

namespace wildrise {
using namespace olb::descriptors;
using Desc=PARTICLE_DESCRIPTOR<3,GENERAL_TMP<3>>;
using Particle=olb::particles::Particle<double,Desc>;
using System=olb::particles::ParticleSystem<double,Desc>;
using V=olb::Vector<double,3>;
using Path=std::filesystem::path;
constexpr double pi=3.14159265358979323846;
double norm(V x){return std::sqrt(x*x);}
V unit(V x){return x/norm(x);}
int mod(int i,int n){i%=n;return i<0?i+n:i;}
template<class T> void input(std::ifstream& f,T* p,size_t n){f.read(reinterpret_cast<char*>(p),n*sizeof(T));if(!f)throw std::runtime_error("Incomplete field file");}
struct Map{double b,metric,K; V w;};
struct Clock{int f;double a;};
struct Chart{int id;V n;Map m;double r,h,s;};
struct Field{
 int nf,nb,nt,np,n;double L,df,d,D,tg,kap;
 std::vector<double> centers;std::vector<float> maps,raw,extra,faces;double H=0;
 Field(Path cp,Path folder){
  std::ifstream f(cp,std::ios::binary);int dims[5];double p[4];input(f,dims,5);input(f,p,4);
  nf=dims[0];nb=dims[1];nt=dims[2];np=dims[3];n=dims[4];L=p[0];df=p[1];d=p[2];D=p[3];
  if(nf<2 || nb<1 || nt<4 || np%2 || n<4)throw std::runtime_error("Bad field dimensions");
  tg=std::sqrt(d/9.80665);kap=D*tg/(d*d);
  centers.resize(size_t(nf)*nb*3);maps.resize(size_t(nf)*nb*nt*np*6);input(f,centers.data(),centers.size());input(f,maps.data(),maps.size());
  if(f.peek()!=std::ifstream::traits_type::eof())throw std::runtime_error("Unexpected chart bytes");
  size_t len=size_t(n)*n*n*4;raw.resize(nf*len);
  for(int i=0;i<nf;++i){char fn[64];std::snprintf(fn,sizeof(fn),"frame_%04d.f32",i);std::ifstream fi(folder/fn,std::ios::binary);input(fi,&raw[i*len],len);if(fi.peek()!=std::ifstream::traits_type::eof())throw std::runtime_error("Unexpected frame bytes");}
  Path sp=cp.parent_path()/"shell.bin";
  if(std::filesystem::exists(sp)){
   std::ifstream side(sp,std::ios::binary);input(side,&H,1);extra.resize(size_t(nf)*nb*nt*np*10);input(side,extra.data(),extra.size());
   if(H<=0 || side.peek()!=std::ifstream::traits_type::eof())throw std::runtime_error("Bad matched shell");
   size_t sz=size_t(n)*n*n*3;faces.resize(nf*sz);
   for(int i=0;i<nf;++i){char fn[64];std::snprintf(fn,sizeof(fn),"face_%04d.f32",i);std::ifstream fi(cp.parent_path()/fn,std::ios::binary);input(fi,&faces[i*sz],sz);}
   raw.clear();raw.shrink_to_fit();
  }
 }
 Clock time(double t)const{double i=std::max(0.,t/df);int k=std::min(nf-2,int(i));return {k,std::clamp(i-k,0.,1.)};}
 V center(int i,int j)const{const double* p=&centers[(i*nb+j)*3];return {p[0],p[1],p[2]};}
 V center(Clock t,int j)const{return (1.-t.a)*center(t.f,j)+t.a*center(t.f+1,j);}
 V periodic(V v)const{for(int j=0;j<3;++j)v[j]-=L*std::nearbyint(v[j]/L);return v;}
 Map lookup(Clock t,int b,V dir)const{
  auto angle=std::atan2(dir[2],dir[1]);if(angle<0)angle+=2*pi;
  double it=std::acos(std::clamp(dir[0],-1.,1.))*nt/pi-.5,ip=angle*np/(2*pi);
  int ti=std::floor(it),pj=std::floor(ip);double tt=it-ti,pp=ip-pj;std::array<double,6> m{};
  for(int a=0;a<2;++a){int i=ti+a,add=0;if(i<0){i=-1-i;add=np/2;}if(i>=nt){i=2*nt-1-i;add=np/2;}
   for(int h=0;h<2;++h){int j=mod(pj+h+add,np);double w=(a?tt:1-tt)*(h?pp:1-pp);
    size_t k=(((size_t(t.f)*nb+b)*nt+i)*np+j)*6;const float *u=&maps[k],*v=u+size_t(nb)*nt*np*6;
    for(int k=0;k<6;++k)m[k]+=w*((1-t.a)*u[k]+t.a*v[k]);}}
  V w{m[3],m[4],m[5]};return {m[0],m[1],m[2],w-dir*(w*dir)};
 }
 Chart chart(V x,Clock t)const{
  double best=1e20;Chart out{};
  for(int b=0;b<nb;++b){V delta=periodic(x-center(t,b));double r=norm(delta);V dir=r>1e-14?delta/r:V{1,0,0};
   Map m=lookup(t,b,dir);double h=r-m.b,s=h/m.metric;if(s<best){best=s;out={b,dir,m,r,h,s};}}
  return out;
 }
 V flow(Clock t,V x,int id)const{
  V cp=center(t,id);V co=periodic(x-cp);V v(0.);
  // Sample each velocity snapshot in a frame following this gas pocket.
  for(int a=0;a<2;++a){
   V y=(co+center(t.f+a,id))*(n/L)-V(.5);int ix[3];double frac[3];
   for(int j=0;j<3;++j){ix[j]=std::floor(y[j]);frac[j]=y[j]-ix[j];}
   for(int i=0;i<2;++i)for(int j=0;j<2;++j)for(int k=0;k<2;++k){
    size_t pos=(((size_t(t.f+a)*n+mod(ix[0]+i,n))*n+mod(ix[1]+j,n))*n+mod(ix[2]+k,n))*4;
    double w=(a?t.a:1.-t.a)*(i?frac[0]:1-frac[0])*(j?frac[1]:1-frac[1])*(k?frac[2]:1-frac[2]);
    for(int l=0;l<3;++l)v[l]+=w*raw[pos+1+l];
   }}
  return v;
 }
 // Normal quadratic and transverse linear B-splines preserve the discrete
 // divergence of the projected periodic face flux in continuous space.
 V bulk(Clock t,V x)const{
  V u(0.);double dx=L/n;V drift(0.);
  for(int b=0;b<nb;++b)drift+=center(t.f+1,b)-center(t.f,b);
  drift*=1./nb;
  for(int a=0;a<2;++a){
   V y=(x+(a-t.a)*drift)/dx;
   int tang[3],normal[3];double wt[3][2],wn[3][3];
   for(int j=0;j<3;++j){
    tang[j]=std::floor(y[j]-.5);wt[j][1]=y[j]-.5-tang[j];wt[j][0]=1-wt[j][1];
    normal[j]=std::floor(y[j]+.5)-1;
    for(int k=0;k<3;++k){double z=std::abs(y[j]-normal[j]-k);wn[j][k]=z<=.5?.75-z*z:.5*std::pow(std::max(1.5-z,0.),2);}
   }
   for(int j=0;j<3;++j){int k=(j+1)%3,l=(j+2)%3,ix[3];
    for(int z=0;z<3;++z){ix[j]=mod(normal[j]+z,n);
     for(int w=0;w<2;++w){ix[k]=mod(tang[k]+w,n);
      for(int v=0;v<2;++v){ix[l]=mod(tang[l]+v,n);size_t pos=(((size_t(t.f+a)*n+ix[0])*n+ix[1])*n+ix[2])*3+j;
       u[j]+=(a?t.a:1-t.a)*wn[j][z]*wt[k][w]*wt[l][v]*faces[pos];}}}
   }
  }
  return u;
 }
 std::pair<V,double> matched(Clock t,int b,V dir,Map m,double gap)const{
  auto phi=std::atan2(dir[2],dir[1]);if(phi<0)phi+=2*pi;
  double it=std::acos(std::clamp(dir[0],-1.,1.))*nt/pi-.5,ip=phi*np/(2*pi);
  int ti=std::floor(it),pj=std::floor(ip);double tt=it-ti,pp=ip-pj;std::array<double,10> e{};
  for(int ia=0;ia<2;++ia){int i=ti+ia,add=0;if(i<0){i=-1-i;add=np/2;}if(i>=nt){i=2*nt-1-i;add=np/2;}
   for(int ib=0;ib<2;++ib){int j=mod(pj+ib+add,np);double w=(ia?tt:1-tt)*(ib?pp:1-pp);
    size_t k=(((size_t(t.f)*nb+b)*nt+i)*np+j)*10;const float *u=&extra[k],*v=u+size_t(nb)*nt*np*10;
    for(int l=0;l<10;++l)e[l]+=w*((1-t.a)*u[l]+t.a*v[l]);}}
  const double h=std::clamp(gap,0.,H),z=h/H,r=m.b+h;
  // B=10z^3-15z^4+6z^5. B/h is evaluated without division by h.
  double Bh=z*z*(10.+z*(-15.+6*z))/H,Bp=30*z*z*(1.-z)*(1.-z)/H;
  V grad{e[4],e[5],e[6]},outer{e[7],e[8],e[9]};
  V w=((1-z)*m.b*m.w+z*outer+Bp*grad)/r;w-=dir*(w*dir);
  double K=(-(2*m.b+h)*e[0]-e[1]-.5*z*(e[2]-e[1])+Bh*e[3])/(r*r);
  return {w,K};
 }
 V advect(V x,Chart c,double dt,Clock t0,Clock tm,Clock t1,double match)const{
  if(H>0){
   if(c.h>=H){V y=x-bulk(t0,x)*(.5*dt);return x-bulk(tm,y)*dt;}
   auto [w,K]=matched(t0,c.id,c.n,c.m,c.h);
   V nm=unit(c.n-w*(.5*dt/c.r));Map mid=lookup(tm,c.id,nm);
   double hm=c.h*std::exp(std::clamp(-.5*dt*K,-1.,1.));
   auto [wm,Km]=matched(tm,c.id,nm,mid,hm);
   V nn=unit(c.n-wm*(dt/(mid.b+hm)));Map end=lookup(t1,c.id,nn);
   return center(t1,c.id)+nn*(end.b+c.h*std::exp(std::clamp(-dt*Km,-1.,1.)));
  }
  double s=std::max(c.s,1e-12);V cart(0.),shell(0.);
  if(s>match*.5){
   V h=x-flow(t0,x,c.id)*(.5*dt);cart=x-flow(tm,h,c.id)*dt;
  }
  if(s<match){
   V nm=unit(c.n-c.m.w*(.5*dt/c.r));Map mid=lookup(tm,c.id,nm);
   double hm=c.h*std::exp(std::clamp(-.5*dt*c.m.K,-1.,1.));
   V nn=unit(c.n-mid.w*(dt/(mid.b+hm)));Map end=lookup(t1,c.id,nn);
   double hn=c.h*std::exp(std::clamp(-dt*mid.K,-1.,1.));
   shell=center(t1,c.id)+nn*(end.b+hn);
   if(s<=.5*match)return shell;
   double a=std::clamp(2*s/match-1.,0.,1.);a=a*a*(3-2*a);return shell+a*periodic(cart-shell);
  }
  return cart;
 }
};
struct Rep{
 std::mt19937_64 r;std::normal_distribution<double> norm;std::uniform_real_distribution<double> U;
 double flux=0.,area=0.,second=0.;long long done=0,hit=0,swept=0,reject=0,steps=0;
};
struct Input{int reps,n,seed,mode;double first,last,dt,scale,match;};
struct Oxygen final:olb::particles::dynamics::ParticleDynamics<double,Desc>{
 Field& field;std::vector<Rep>& reps;Input p;double kap,eps;
 Oxygen(Field& f,std::vector<Rep>& r,Input o):field(f),reps(r),p(o){kap=field.kap;eps=p.scale*std::sqrt(kap);}
 void process(Particle& part,double)override{
  int id=part.getId(),rep=id/p.n,j=id%p.n;Rep& s=reps[rep];
  double t=p.first+(p.last-p.first)*s.U(s.r);Clock a=field.time(t);V x(0.);double wt=1.;
  const bool surface=p.mode==0;
  if(surface){
   // Interleave bubble and angular strata; sample each bubble equally often.
   int b=j%field.nb,per=p.n/field.nb;double co=2.*((j/field.nb)+s.U(s.r))/per-1.,ph=2*pi*s.U(s.r),sn=std::sqrt(1.-co*co);
   V dir{co,sn*std::cos(ph),sn*std::sin(ph)};auto m=field.lookup(a,b,dir);
   x=field.center(a,b)+dir*(m.b+eps*m.metric);
   wt=4*pi*field.nb*m.b*m.b*m.metric;s.area+=wt;
  }else{for(int d=0;d<3;++d)x[d]=field.L*s.U(s.r);}
  Chart old=field.chart(x,a);
  if(old.s<=0){++s.reject;return;}
  bool hit=false;
  for(;t>1e-10;){
   double h=std::min(t,p.dt);Clock mid=field.time(t-.5*h),end=field.time(t-h);
   V adv=field.advect(x,old,h,a,mid,end,p.match);
   Chart before=field.chart(adv,end);s.steps++;
   if(before.s<=0){++s.swept;hit=true;break;}
   x=adv;
   if(p.mode!=2){
    double kdt=kap*h,sd=std::sqrt(2*kdt);for(int i=0;i<3;++i)x[i]+=sd*s.norm(s.r);
    Chart after=field.chart(x,end);
    if(after.s<=0 || (before.s*after.s<32*kdt && s.U(s.r)<std::exp(-before.s*after.s/kdt))){hit=true;break;}
    old=after;
   }else old=before;
   t-=h;a=end;
  }
  ++s.done;s.hit+=hit;
  if(surface && !hit)s.flux+=wt*kap/eps;
  part.setField<GENERAL,POSITION>(x);
 }
};
void run(Field& f,Input o,const Path& file){
 if(o.n%f.nb || !(o.dt>0 && o.scale>0 && o.match>0 && o.last<=f.df*(f.nf-1)+1e-7 && o.first>=0 && o.last>=o.first) || o.mode<0 || o.mode>2)throw std::runtime_error("Bad transport case");
 std::vector<Rep> reps(o.reps);System particles(size_t(o.n)*o.reps);
 for(int i=0;i<o.reps;++i){std::seed_seq s{unsigned(o.seed),unsigned(i)};reps[i].r.seed(s);}
 particles.defineDynamics<Oxygen>(f,reps,o);
 #pragma omp parallel for schedule(static)
 for(int i=0;i<o.reps;++i)particles.process(size_t(i)*o.n,size_t(i+1)*o.n,1.);
 std::ofstream out(file);out<<std::setprecision(16)<<"rep done gas_starts gas_hits swept_hits steps area_d2 flux_d3_per_tg\n";
 for(int i=0;i<o.reps;++i){auto& r=reps[i];if(r.done+r.reject!=o.n || (o.mode==0 && r.reject))throw std::runtime_error("Incomplete particle sample");
  out<<i<<" "<<r.done<<" "<<r.reject<<" "<<r.hit<<" "<<r.swept<<" "<<r.steps<<" "<<r.area/o.n<<" "<<r.flux/o.n<<"\n";}
}
}
int main(int argc,char** argv){olb::initialize(&argc,&argv,false,false);
 try{if(argc!=13)throw std::runtime_error("charts frames reps paths seed mode first last dt gap match output");
 wildrise::Field f(argv[1],argv[2]);wildrise::Input p{std::stoi(argv[3]),std::stoi(argv[4]),std::stoi(argv[5]),std::stoi(argv[6]),std::stod(argv[7]),std::stod(argv[8]),std::stod(argv[9]),std::stod(argv[10]),std::stod(argv[11])};
 wildrise::run(f,p,argv[12]);}catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}}
