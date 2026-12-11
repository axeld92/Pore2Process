// SPDX-License-Identifier: GPL-2.0-or-later
// 3D batch bubble column. Only the feed controls the volume of gas introduced.
#include <olb.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <random>
#include <vector>
namespace column {
using namespace olb;using namespace olb::descriptors;
using V=olb::Vector<double,3>;using D=D3Q19<FORCE>;
using Model=Case<names::NavierStokes,Lattice<double,D>>;
using Liquid=dynamics::Tuple<double,D,momenta::BulkTuple,equilibria::SecondOrder,
 collision::SmagorinskyEffectiveOmega<collision::TRT>,forcing::Guo<momenta::ForcedWithStress>>;
using PD=PARTICLE_DESCRIPTOR<3,GENERAL_TMP<3>,MOBILITY_VERLET_NO_ANGLE<3>>;
using System=particles::ParticleSystem<double,PD>;
const double pi=std::numbers::pi;
double norm(V v){return std::sqrt(v*v);}
V cross(V a,V b){return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};}
struct Config{
 int N,seed,drag,coupled,single,fixed,nclass,nz,steps,stride;double end,discard,jg,Hset,lambda,exchange,ell,ahead,lift,wall,cs,emitter,offset,g,nu,rho,rg,sigma,col,VL,uref;
 double dx,dt,H0,Hgrid,R,A,Q,ratio;std::vector<double> diam,weights;
 explicit Config(const char* path){std::ifstream f(path);
 f>>N>>end>>discard>>seed>>drag>>coupled>>jg>>single>>Hset>>lambda>>exchange>>ell>>ahead>>lift>>wall>>cs>>emitter>>offset>>fixed>>g>>nu>>rho>>rg>>sigma>>col>>VL>>uref>>nclass;
 if(!f || nclass<1 || N<6 || end<=discard || jg<0 || (drag==0 && uref<=0))throw std::runtime_error("Invalid run inputs");
 for(int i=0;i<nclass;i++){double d,w;f>>d>>w;if(!f || d<=0 || w<0)throw std::runtime_error("Invalid size");diam.push_back(d);weights.push_back(w);}
 R=col/2;A=pi*R*R;Q=jg*A;H0=VL/A;dx=col/N;nz=std::lround((Hset?Hset:H0)/dx);Hgrid=nz*dx;
 steps=std::ceil(end/(lambda*dx));dt=end/steps;stride=std::max(1,int(std::lround(exchange/dt)));ratio=rg/rho;
 }
 double dragRate(double d,double speed)const{
  if(drag==0)return g*(1-ratio)*speed/(uref*uref);
  double Re=std::max(1e-12,speed*d/nu),Eo=(rho-rg)*g*d*d/sigma,S=1+.15*std::pow(Re,.687);
  double cdre=drag==1?std::min(16*S,48.):drag==2?std::min(24*S,72.):24*S;
  return .75*nu/(d*d)*std::max(cdre,Re*(8./3.)*Eo/(Eo+4));
 }
};
}
#include "exchange.h"
namespace column {
struct Detail {double birth,d,vol;int group;};
struct GroupStats{double injected=0,vented=0,inv=0,lifetime=0,crossed=0;long long exits=0;};
struct Bubbles{
 Config& p;System ps;std::vector<Detail> data;std::vector<GroupStats> gs;
 std::mt19937_64 rng;std::uniform_real_distribution<double> unif;std::discrete_distribution<int> pick;
 double gas=0,in=0,out=0,life=0,feedScheduled=0,highestForceErr=0,invTime=0,nextTime=0;int nextGroup=0;
 int births=0,vents=0;double sampleU=0,sampleV=0,sampleW=0,sampleWV=0;
 Bubbles(Config& cfg):p(cfg),ps(1024),gs(p.nclass),rng(p.seed),pick(p.weights.begin(),p.weights.end()){schedule();}
 double height()const{return p.fixed?p.H0:p.H0+gas/p.A;}
 double vol(int i)const{return pi*std::pow(p.diam[i],3)/6;}
 void schedule(){nextGroup=pick(rng);feedScheduled+=vol(nextGroup);nextTime=p.Q>0?feedScheduled/p.Q:1e30;}
 void add(int k,double birth){
  double d=p.diam[k],v=vol(k);if(data.size()==ps.size())ps.extend();
  auto b=ps.get(data.size());double r=p.single?0.:p.emitter*(p.R-.5*d)*std::sqrt(unif(rng)),a=2*pi*unif(rng);
  V pos{r*std::cos(a),r*std::sin(a),p.offset*d};V u(0.);b.template setField<GENERAL,POSITION>(pos);b.template setField<MOBILITY,VELOCITY>(u);
  data.push_back({birth,d,v,k});gas+=v;in+=v;births++;gs[k].injected+=v;
 }
 void remove(size_t i,double t){
  auto e=data[i];double age=t-e.birth;gas-=e.vol;out+=e.vol;life+=age*e.vol;vents++;
  auto& s=gs[e.group];s.vented+=e.vol;s.lifetime+=e.vol*age;s.exits++;
  int last=data.size()-1;if(int(i)!=last){auto b=ps.get(i),l=ps.get(last);auto v=l.template getField<MOBILITY,VELOCITY>(),x=l.template getField<GENERAL,POSITION>();b.template setField<GENERAL,POSITION>(x);b.template setField<MOBILITY,VELOCITY>(v);data[i]=data[last];}
  data.pop_back();if(data.empty())gas=0;
 }
 V map(V x,double H)const{x[2]=std::clamp(x[2]/H,0.,1.)*p.Hgrid;return x;}
 void forces(Exchange& X){
  double expected=0,H=height();
  for(size_t i=0;i<data.size();i++){
   auto b=ps.get(i);V x=b.template getField<GENERAL,POSITION>();auto s=X.weights(map(x,H),true);
   V Du=X.interp(s,&Bin::acc);V f=data[i].vol*(V{0.,0.,(1-p.ratio)*p.g}+Du);X.deposit(s,data[i].vol,f);expected+=f[2];
  }
  expectedForce=expected;
 }
 double expectedForce=0;
 void advance(Exchange& X,double t){
  double t1=t+p.dt;
  if(p.single && births==0)add(0,0);
  while(nextTime<=t1){add(nextGroup,nextTime);schedule();}
  const double H=height();sampleU=sampleV=sampleW=sampleWV=0.;
  for(size_t i=0;i<data.size();){
   Detail info=data[i];auto b=ps.get(i);V x=b.template getField<GENERAL,POSITION>(),v=b.template getField<MOBILITY,VELOCITY>();
   double dt=std::min(p.dt,t1-info.birth);double r=std::hypot(x[0],x[1]);V sample=x;sample[2]+=p.ahead*info.d;
   auto s=X.weights(map(sample,H),true);V u=X.interp(s,&Bin::u),om=X.interp(s,&Bin::curl),Du=X.interp(s,&Bin::acc);
   V rel=v-u;double speed=norm(rel),ma=.5+p.ratio,cl=p.lift*std::tanh(.121*speed*info.d/p.nu);
   V force=V{0.,0.,p.g*(1-p.ratio)}+(1.+.5)*Du-cl*cross(rel,om);
   if(r>1e-12 && p.wall){V radial{x[0]/r,x[1]/r,0.};V tang=rel-radial*(rel*radial);
    double dist=std::max(.5*info.d,p.R-r);force-=p.wall*std::max(0.,-.01/info.d+.05/dist)*(tang*tang)*radial;}
   // Midpoint estimates the nonlinear drag coefficient. An exponential step
   // integrates the resulting linear relaxation exactly for fixed liquid velocity.
   double k=p.dragRate(info.d,speed)/ma;V fm=force/ma;
   auto evolve=[&](double a,double hh){double e=std::exp(-a*hh);return u+e*rel+(a>1e-12?-std::expm1(-a*hh)/a:hh)*fm;};
   V vm=evolve(k,.5*dt);k=p.dragRate(info.d,norm(vm-u))/ma;V vn=evolve(k,dt),xn=x+.5*dt*(v+vn);
   double maxr=p.R-.5*info.d;double rr=std::hypot(xn[0],xn[1]);if(rr>maxr){V nd{xn[0]/rr,xn[1]/rr,0.};xn-=nd*(rr-maxr);vn-=nd*std::max(0.,vn*nd);}
   if(xn[2]<0){xn[2]=0.;vn[2]=std::max(vn[2],0.);}
   if(!std::isfinite(vn*vn) || norm(vn)>2.)throw std::runtime_error("Nonphysical bubble speed at "+std::to_string(t));
   if(x[2]<.04 && xn[2]>=.04)gs[info.group].crossed+=info.vol;
   double top=H-p.offset*info.d;
   if(xn[2]>=top){double part=(xn[2]!=x[2])?std::clamp((top-x[2])/(xn[2]-x[2]),0.,1.):0.;
    invTime+=info.vol*dt*part;remove(i,t1-dt*(1-part));continue;}
   invTime+=info.vol*dt;b.template setField<GENERAL,POSITION>(xn);b.template setField<MOBILITY,VELOCITY>(vn);
   sampleU+=info.vol*u[2];sampleV+=info.vol*vn[2];sampleW+=info.vol*(vn[2]-u[2]);sampleWV+=info.vol; i++;
  }
 }
 double activeAge(double t)const{double sum=0.;for(auto& d:data)sum+=d.vol*(t-d.birth);return sum;}
};
struct RadStats{double uz=0,ur=0,speed=0,alpha=0,count=0;};
void run(Config& p){
 const double mid=(p.N+1)*.5;IndicatorCuboid3D<double> box({double(p.N+1),double(p.N+1),double(p.nz+1)},{0,0,0});
 Mesh<double,3> mesh(box,1.,1);mesh.setOverlap(2);Model::ParametersD pm;Model m(pm,mesh);
 auto& g=m.getGeometry();g.rename(0,2);
 IndicatorCylinder3D<double> fluid({mid,mid,.5},{mid,mid,p.nz+.5},p.N/2.);
 IndicatorCylinder3D<double> lid({mid,mid,p.nz+.75},{mid,mid,p.nz+1.25},p.N/2.);
 g.rename(2,1,fluid);g.rename(2,3,lid);
 auto& l=m.getLattice(names::NavierStokes{});
 l.setUnitConverter<UnitConverter<double,D>>(p.dx,p.dt,p.col,.1,p.nu,p.rho);
 auto all=g.getMaterialIndicator({1,2,3});l.defineDynamics<Liquid>(g.getMaterialIndicator(1));
 boundary::set<boundary::BounceBack>(l,g,2);boundary::set<boundary::FullSlip>(l,g,3);
 double tau=.5+3*p.nu*p.dt/(p.dx*p.dx);l.setParameter<OMEGA>(1./tau);
 l.setParameter<collision::TRT::MAGIC>((tau-.5)*.5);l.setParameter<collision::LES::SMAGORINSKY>(p.cs);
 AnalyticalConst3D<double,double> one(1.),rest(0.,0.,0.);l.iniEquilibrium(all,one,rest);l.defineField<FORCE>(all,rest);l.initialize();l.setStatisticsOff();
 auto& bl=l.getBlock(0);auto& geo=g.getBlockGeometry(0);int ncell=g.getStatistics().getNvoxel(1);
 double dv=p.A*p.Hgrid/ncell;Exchange X(p.R,p.Hgrid,p.ell,dv,p.dx,p.dt,p.nz+2);
 bl.forCoreSpatialLocations([&](int i,int j,int k){if(geo.getMaterial(i,j,k)==1){X.add(bl.getCellId(i,j,k),{(i-mid)*p.dx,(j-mid)*p.dx,(k-.5)*p.dx},k);}});
 if((int)X.nodes.size()!=ncell || p.nz<3)throw std::runtime_error("Incomplete cylinder");
 std::ofstream hist("history.dat");hist<<std::setprecision(14)<<"time_s active births vents gas_m3 injected_m3 vented_m3 inventory_time_m3s exited_age_m3s active_age_m3s height_m mean_bubble_z mean_local_water_z mean_slip_z core_z outer_z up_m3_s down_m3_s rms_liquid max_liquid max_mach rho_min rho_max proj_error\n";
 std::ofstream sizes("classes.dat");sizes<<std::setprecision(14)<<"time_s class diameter_m volume_in volume_out exit_volume_time volume_at_40mm\n";
 std::ofstream snaps("profiles.dat");snaps<<std::setprecision(12)<<"time_s zbin rbin uz_m_s ur_m_s speed_m_s void cell_count\n";
 std::ofstream path("single.dat");path<<std::setprecision(14)<<"time_s z_m vz_m_s\n";
 std::cout<<"cells "<<ncell<<" dx "<<p.dx<<" dz_count "<<p.nz<<" tau "<<tau<<" dt "<<p.dt<<" coupling_stride "<<p.stride<<" analytic_dV / lattice_dV "<<dv/std::pow(p.dx,3)<<std::endl;
 Bubbles b(p);double nextLog=0,nextProfile=.25;int nsample=0;double fields[12]{};
 auto log=[&](double t){
  std::array<std::array<RadStats,8>,5> rad{};double core=0,nc=0,outer=0,no=0,up=0,down=0,sl=0,en=0,umax=0,mn=1e9,mx=0;bool profile=t+1e-10>=nextProfile;
  for(auto& n:X.nodes){auto c=bl.get(n.id);double u0[3],rho;c.computeRhoU(rho,u0);V u{u0[0],u0[1],u0[2]};u*=p.dx/p.dt;
   double r=std::hypot(n.x[0],n.x[1])/p.R,z=n.x[2]/p.Hgrid,speed=norm(u);
   if(!std::isfinite(speed) || !std::isfinite(rho) || rho<.85 || rho>1.15 || speed*p.dt/p.dx>.27)throw std::runtime_error("Unstable liquid at "+std::to_string(t));
   en+=speed*speed;umax=std::max(umax,speed);mn=std::min(mn,rho);mx=std::max(mx,rho);
   if(z>.25 && z<.75){if(r<.5){core+=u[2];nc++;}if(r>.75){outer+=u[2];no++;}
    up+=std::max(0.,u[2]);down+=std::max(0.,-u[2]);sl++;}
   if(profile){auto& a=rad[std::min(4,int(z*5))][std::min(7,int(r*8))];double frac=0;
    for(int i=0;i<8;i++){auto& bb=X.bins[n.s.idx[i]];if(bb.vol)frac+=n.s.w[i]*bb.gas/bb.vol;}
    a.uz+=u[2];a.ur+=(n.x[0]*u[0]+n.x[1]*u[1])/(r*p.R+1e-15);a.speed+=speed;a.alpha+=frac;a.count++;}
  }
  double den=std::max(1e-30,b.sampleWV);
  hist<<t<<" "<<b.data.size()<<" "<<b.births<<" "<<b.vents<<" "<<b.gas<<" "<<b.in<<" "<<b.out<<" "<<b.invTime<<" "<<b.life<<" "<<b.activeAge(t)<<" "<<(p.H0+b.gas/p.A)<<" "<<b.sampleV/den<<" "<<b.sampleU/den<<" "<<b.sampleW/den<<" "<<core/nc<<" "<<outer/no<<" "<<up/sl*p.A<<" "<<down/sl*p.A<<" "<<std::sqrt(en/ncell)<<" "<<umax<<" "<<umax*p.dt/p.dx*std::sqrt(3.)<<" "<<mn<<" "<<mx<<" "<<b.highestForceErr<<"\n";
  for(int k=0;k<p.nclass;k++){auto& s=b.gs[k];sizes<<t<<" "<<k<<" "<<p.diam[k]<<" "<<s.injected<<" "<<s.vented<<" "<<s.lifetime<<" "<<s.crossed<<"\n";}
  if(profile){for(int i=0;i<5;i++)for(int j=0;j<8;j++){auto &v=rad[i][j];if(v.count)snaps<<t<<" "<<i<<" "<<j<<" "<<v.uz/v.count<<" "<<v.ur/v.count<<" "<<v.speed/v.count<<" "<<v.alpha/v.count<<" "<<v.count<<"\n";}nextProfile+=.25;}
  hist.flush();sizes.flush();if(profile)snaps.flush();
 };
 log(0.);nextLog=.05;
 for(int i=0;i<p.steps;i++){
  double t=i*p.dt;
  if(i%p.stride==0){X.gather(bl,p.stride*p.dt);b.forces(X);double raw=X.scatter(bl,p.coupled);
   b.highestForceErr=std::max(b.highestForceErr,std::abs(raw-b.expectedForce)/std::max(1e-14,std::abs(b.expectedForce)));}
  b.advance(X,t);l.collideAndStream();double end=(i+1)*p.dt;
  if(p.single && b.data.size()){auto bb=b.ps.get(0);auto x=bb.template getField<GENERAL,POSITION>(),v=bb.template getField<MOBILITY,VELOCITY>();path<<end<<" "<<x[2]<<" "<<v[2]<<"\n";}
  if(end+1e-10>=nextLog || i+1==p.steps){log(end);nextLog+=.05;}
 }
}
}
int main(int argc,char** argv){olb::initialize(&argc,&argv,false,false);try{if(argc!=2)return 2;column::Config p(argv[1]);column::run(p);}catch(std::exception& e){std::cerr<<e.what()<<"\n";return 1;}}
