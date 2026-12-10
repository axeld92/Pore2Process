// SPDX-License-Identifier: GPL-2.0-or-later
// Project application of OpenLB 1.9r0 examples/freeSurface/basicRisingBubble3d.
// Pressure increment for a closed gas pocket in a periodic hydrostatic gauge.
#include <olb.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <sstream>
#include <vector>

namespace rise {
using namespace olb;
using namespace olb::descriptors;
namespace fs=olb::FreeSurface;
struct Gauge: FIELD_BASE<1> {};
using L=D3Q27<FORCE,fs::MASS,fs::EPSILON,fs::CELL_TYPE,fs::CELL_FLAGS,fs::TEMP_MASS_EXCHANGE,
              fs::PREVIOUS_VELOCITY,fs::HAS_INTERFACE_NBRS,Gauge>;
using Model=Case<names::NavierStokes,Lattice<double,L>>;
using V=Vector<double,3>;
using P=std::array<double,3>;
struct GasPressure {
  static constexpr OperatorScope scope=OperatorScope::PerCell;
  int getPriority() const {return 3;} // after stock missing-link reconstruction (2)
  template<class CELL> void apply(CELL& c) any_platform {
    using D=typename CELL::descriptor_t;
    using T=typename CELL::value_t;
    if(!fs::isCellType(c,fs::Type::Interface)) return;
    T dr=c.template getField<Gauge>();
    auto u=c.template getField<fs::PREVIOUS_VELOCITY>();
    T us=u*u;
    for(int i=1;i<D::q;++i) {
      auto other=c.neighbor(descriptors::c<D>(i));
      if(!fs::isCellType(other,fs::Type::Gas)) continue;
      T cu=0;for(int j=0;j<3;++j)cu+=descriptors::c<D>(i,j)*u[j];
      c[descriptors::opposite<D>(i)]+=2*descriptors::t<T,D>(i)*dr*(1+4.5*cu*cu-1.5*us);
    }
  }
};
double wrap(double a,int n){return a-n*std::nearbyint(a/n);}
struct Bubble { P c; double rad,vol0=0.,vol=0.; };
struct Config {
  int n,nx,ny,nz,steps,every,snap,update;
  double d,rho,nu,sigma,g,lambda,pabs,les;
  std::vector<Bubble> b; std::string method;
  double dx,dt,slu,glu,eps,bulk;
  std::array<int,3> dim;
  explicit Config(const char* file) {
    std::ifstream f(file);int k;
    f>>n>>nx>>ny>>nz>>steps>>every>>snap>>update>>d>>rho>>nu>>sigma>>g>>lambda>>pabs>>les>>method>>k;
    if(!f || k<1 || k>12 || n<6 || steps<1 || every<1 || snap<1 || update<1) throw std::runtime_error("Bad configuration");
    dim={nx,ny,nz}; dx=d/n;dt=lambda*dx/std::sqrt(sigma/(rho*d));
    slu=sigma*dt*dt/(rho*dx*dx*dx);glu=g*dt*dt/dx;bulk=pabs*dt*dt/(rho*dx*dx);
    double vol=0.;
    for(int i=0;i<k;++i){Bubble q; f>>q.c[0]>>q.c[1]>>q.c[2]>>q.rad;
      if(!f || q.rad<=0)throw std::runtime_error("Bad bubble specification");
      for(int j=0;j<3;++j)q.c[j]*=dim[j]; q.rad*=n;vol+=4*std::numbers::pi*std::pow(q.rad,3)/3;b.push_back(q);}
    eps=vol/(nx*ny*nz);
  }
  int nearest(P x,P& disp)const {
    int id=0;double best=1e30;
    for(std::size_t i=0;i<b.size();++i){P ds{};double dist=0;for(int j=0;j<3;++j){ds[j]=wrap(x[j]-b[i].c[j],dim[j]);dist+=ds[j]*ds[j];}
      if(dist<best){best=dist; id=i;disp=ds;}}
    return id;
  }
};
void run(Config& p) {
  IndicatorCuboid3D<double> box({double(p.nx-1),double(p.ny-1),double(p.nz-1)},{0.,0.,0.});
  Mesh<double,3> mesh(box,1.,1); mesh.setOverlap(3);mesh.getCuboidDecomposition().setPeriodicity({true,true,true});
  Model::ParametersD params;Model model(params,mesh);
  auto& geo=model.getGeometry();geo.rename(0,1);
  if(geo.getStatistics().getNvoxel(1)!=size_t(p.nx)*p.ny*p.nz)throw std::runtime_error("Mesh size mismatch");
  auto& l=model.getLattice(names::NavierStokes{}); auto all=geo.getMaterialIndicator(1);
  l.setUnitConverter<UnitConverter<double,L>>(p.dx,p.dt,p.d,std::sqrt(p.sigma/(p.rho*p.d)),p.nu,p.rho);
  const double tau=.5+3*p.nu*p.dt/(p.dx*p.dx);
  if(p.method=="trt"){
    l.defineDynamics<ForcedTRTdynamics<double,L>>(all);l.setParameter<collision::TRT::MAGIC>((tau-.5)*.5);
  } else if(p.method=="smag"){
    l.defineDynamics<SmagorinskyForcedBGKdynamics<double,L>>(all);l.setParameter<collision::LES::SMAGORINSKY>(p.les);
  } else throw std::runtime_error("Unknown dynamics");
  l.setParameter<OMEGA>(1./tau);
  AnalyticalConst3D<double,double> one(1.),rest(0.,0.,0.);
  l.iniEquilibrium(all,one,rest);
  auto& block=l.getBlock(0);
  auto visit=[&](auto fn){block.forCoreSpatialLocations([&](int x,int y,int z){auto c=block.get({x,y,z});fn(c,x,y,z);});};
  visit([&](auto& cell,int x,int y,int z){
    P ds{};auto& b=p.b[p.nearest({double(x),double(y),double(z)},ds)];
    double r=std::sqrt(ds[0]*ds[0]+ds[1]*ds[1]+ds[2]*ds[2]), gas=0.;
    if(r<=b.rad-.87)gas=1.;
    else if(r<b.rad+.87){for(int i=0;i<6;++i)for(int j=0;j<6;++j)for(int k=0;k<6;++k){
      double a=ds[0]+(i+.5)/6.-.5,h=ds[1]+(j+.5)/6.-.5,s=ds[2]+(k+.5)/6.-.5;
      gas+=(a*a+h*h+s*s<b.rad*b.rad); }gas/=216.;}
    auto type=gas>=1. ? fs::Type::Gas : (gas>0. || r<b.rad+1.18 ? fs::Type::Interface : fs::Type::Fluid);
    fs::setCellType(cell,type);fs::setCellFlags(cell,fs::Flags::None);
    cell.template setField<fs::MASS>(1.-gas);cell.template setField<fs::EPSILON>(1.-gas);
    cell.template setField<fs::PREVIOUS_VELOCITY>(V(0.));cell.template setField<FORCE>(V{0.,0.,-p.eps*p.glu});
    b.vol0+=gas;
  });
  for(auto& b:p.b)b.vol=b.vol0;
  fs::initialize(l);l.initialize();l.setStatisticsOff();
  FreeSurface3DSetup<double,L> handler(l);handler.addPostProcessor();
  l.addPostProcessor<fs::Stage1>(meta::id<GasPressure>{});
  l.setParameter<fs::DROP_ISOLATED_CELLS>(true);l.setParameter<fs::TRANSITION>(.01);l.setParameter<fs::LONELY_THRESHOLD>(.1);
  l.setParameter<fs::HAS_SURFACE_TENSION>(true);l.setParameter<fs::SURFACE_TENSION_PARAMETER>(p.slu);
  l.setParameter<fs::FORCE_DENSITY>({0.,0.,-p.eps*p.glu});
  std::ofstream history("history.dat");history<<std::setprecision(14);
  history<<"step t_s id gas_cells x y z aspect_xy_z mean_liquid_w_m_s max_liquid_speed_m_s\n";
  std::cout<<"dx="<<p.dx<<" dt="<<p.dt<<" tau="<<tau<<" sigma_lu="<<p.slu<<" pressure_bulk_lu="<<p.bulk<<" eps="<<p.eps<<std::endl;
  for(int t=0;t<=p.steps;++t){
    if(t)l.collideAndStream();
    if(t%p.update && t%p.every && t%p.snap && t!=p.steps)continue;
    bool log=!(t%p.every) || t==p.steps, dump=!(t%p.snap) || t==p.steps;
    struct Sum{double vol=0.;P m{},m2{};};
    std::vector<Sum> sums(p.b.size());double lw=0.,lv=0.,vmax=0.;
    std::vector<float> field;if(dump)field.resize(size_t(p.nx)*p.ny*p.nz*4);
    visit([&](auto& cell,int x,int y,int z){
      auto type=cell.template getField<fs::CELL_TYPE>(); double frac=type==fs::Type::Gas?0.:(type==fs::Type::Fluid?1.:cell.template getField<fs::EPSILON>());
      const double gas=1.-frac;
      if(!std::isfinite(frac))throw std::runtime_error("Nonfinite free surface");
      if(gas!=0.){P ds{};int i=p.nearest({double(x),double(y),double(z)},ds);auto& s=sums[i];s.vol+=gas;
        for(int j=0;j<3;++j){s.m[j]+=gas*ds[j]; s.m2[j]+=gas*ds[j]*ds[j];}}
      if(dump || log){
        double u[3]={};if(type!=fs::Type::Gas)cell.computeU(u);
        double speed=std::sqrt(u[0]*u[0]+u[1]*u[1]+u[2]*u[2]);
        if(!std::isfinite(speed) || speed>.42)throw std::runtime_error("Liquid lattice speed is outside the resolved range at step "+std::to_string(t));
        vmax=std::max(vmax,speed);lw+=frac*u[2];lv+=frac;
        if(dump){auto j=4*((size_t(x)*p.ny+y)*p.nz+z);field[j]=frac;for(int a=0;a<3;++a)field[j+1+a]=u[a]*p.dx/p.dt;}
      }
    });
    for(std::size_t i=0;i<p.b.size();++i){auto& b=p.b[i];auto& s=sums[i];
      if(!(s.vol>.25*b.vol0 && s.vol<2*b.vol0))throw std::runtime_error("Original gas pocket lost at step "+std::to_string(t));
      b.vol=s.vol;for(int j=0;j<3;++j){double delta=s.m[j]/s.vol;b.c[j]+=delta;s.m2[j]=s.m2[j]/s.vol-delta*delta;}
      if(log)history<<t<<" "<<t*p.dt<<" "<<i<<" "<<s.vol<<" "<<b.c[0]<<" "<<b.c[1]<<" "<<b.c[2]<<" "
          <<std::sqrt((s.m2[0]+s.m2[1])/(2*s.m2[2]))<<" "<<lw/lv*p.dx/p.dt<<" "<<vmax*p.dx/p.dt<<"\n";
    }
    if(log)history.flush();
    if(dump){std::ofstream f("frame_"+std::to_string(t)+".f32",std::ios::binary);
      f.write(reinterpret_cast<const char*>(field.data()),field.size()*sizeof(float));if(!f)throw std::runtime_error("Incomplete snapshot");}
    // This is only the incremental ambient gas pressure. Stock OpenLB supplies
    // curvature, mass exchange, conversion and all capillary anti-bounce-back terms.
    if(t%p.update==0)visit([&](auto& cell,int x,int y,int z){
      auto ty=cell.template getField<fs::CELL_TYPE>();
      if(ty==fs::Type::Fluid) {cell.template setField<Gauge>(0.);return;}
      P ds{};auto& b=p.b[p.nearest({double(x),double(y),double(z)},ds)];
      const double pr=2*p.slu/b.rad+(p.bulk+2*p.slu/b.rad)*(b.vol0/b.vol-1.)+(1.-p.eps)*p.glu*ds[2];
      cell.template setField<Gauge>(3*pr);
    });
  }
}
}
int main(int argc,char** argv){olb::initialize(&argc,&argv,false,false);
 try{if(argc!=2)throw std::runtime_error("Supply a configuration file");rise::Config c(argv[1]);rise::run(c);}
 catch(const std::exception& e){std::cerr<<e.what()<<std::endl;return 1;}}
