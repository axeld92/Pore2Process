// SPDX-License-Identifier: GPL-2.0-or-later
// Periodic square-duct adaptation of OpenLB 1.9r0 examples/multiComponent/bubbleChannel2d.
#pragma once
#include <olb.h>
#include <complex>
#include <fstream>
#include <iomanip>
#include <numbers>

namespace carrier {
using namespace olb;
using namespace olb::descriptors;
using Flow = D3Q19<RHO,NABLARHO,FORCE,EXTERNAL_FORCE,TAU_EFF,STATISTIC,SCALAR>;
using Phase = D3Q19<CONV_POPS,FORCE,SOURCE,VELOCITY,OLD_PHIU,STATISTIC,THETA>;
using Model = Case<names::NavierStokes,Lattice<double,Flow>,names::Component1,Lattice<double,Phase>>;
using Hydro = MultiPhaseIncompressibleTRTdynamics<double,Flow>;
using Interface = ConservativePhaseFieldBGKdynamics<double,Phase>;

struct Config {
  int n, steps, every;
  double drive, width;
  static constexpr double nu=.045, reynolds=8., capillary=.08, gasDensity=.2;
  double speed() const { return reynolds*nu/n; }
  double acceleration() const { return drive*28.454*nu*speed()/(n*n); }
};

inline void run(const Config& cfg) {
  const int n=cfg.n, nx=4*n;
  const double tau=.5+3*cfg.nu, sigma=cfg.nu*cfg.speed()/cfg.capillary;
  IndicatorCuboid3D<double> box({double(nx-1),double(n+1),double(n+1)},{0.,0.,0.});
  IndicatorCuboid3D<double> duct({double(nx+6),double(n),double(n)},{-3.,.5,.5});
  Mesh<double,3> mesh(box,1.,1);
  mesh.setOverlap(2);
  mesh.getCuboidDecomposition().setPeriodicity({true,false,false});
  Model::ParametersD params;
  Model model(params,mesh);
  auto& geometry=model.getGeometry();
  geometry.rename(0,2);
  geometry.rename(2,1,duct);
  if (geometry.getStatistics().getNvoxel(1)!=std::size_t(nx)*n*n)
    throw std::runtime_error("Unexpected square-duct volume");

  auto& ns=model.getLattice(names::NavierStokes{});
  auto& phase=model.getLattice(names::Component1{});
  ns.setUnitConverter<UnitConverter<double,Flow>>(1.,1.,double(n),cfg.speed(),cfg.nu,1.);
  phase.setUnitConverter(ns.getUnitConverter());
  dynamics::set<Hydro>(ns,geometry,1);
  dynamics::set<Interface>(phase,geometry,1);
  setBouzidiBoundary(ns,geometry,2,duct);
  setBouzidiPhaseField(phase,geometry,2,duct);
  auto bulk=geometry.getMaterialIndicator(1);
  auto all=geometry.getMaterialIndicator({1,2});
  auto& coupling=model.setCouplingOperator("PhaseFlow",LiangPostProcessor{},
                        names::NavierStokes{},ns,names::Component1{},phase);
  coupling.restrictTo(geometry.getMaterialIndicator(1));
  coupling.setParameter<LiangPostProcessor::RHOS>({cfg.gasDensity,1.});
  coupling.setParameter<LiangPostProcessor::TAUS>({tau,tau});
  coupling.setParameter<LiangPostProcessor::W>(cfg.width);
  coupling.setParameter<LiangPostProcessor::SIGMA>(sigma);
  coupling.setParameter<LiangPostProcessor::SWITCH>(1.);
  ns.setParameter<OMEGA>(1./tau);
  ns.setParameter<collision::TRT::MAGIC>((tau-.5)*(1.6-.5));
  phase.setParameter<OMEGA>(1./.8);
  phase.setParameter<INTERFACE_WIDTH>(cfg.width);
  phase.setParameter<EPSILON>(1.5*cfg.width);
  phase.addPostProcessor<stage::PreCoupling>(bulk,meta::id<RhoStatistics>());
  auto& comm=phase.getCommunicator(stage::PreCoupling());
  comm.requestOverlap(1);
  comm.requestField<STATISTIC>();
  comm.exchangeRequests();

  const Vector<double,3> centre{(nx-1.)/2.,(n+1.)/2.,(n+1.)/2.};
  std::function<double(const Vector<double,3>&)> sphere=
    [&](const Vector<double,3>& p){ return sdf::sphere(p-centre,.42*n); };
  AnalyticalFfromCallableF<3,double,double> phi([&](Vector<double,3> p) -> Vector<double,1> {
    const double distance=sdf::elongation<double,false>(sphere,p,{.48*n,0.,0.},centre);
    return {.5*(1.+std::tanh(2.*distance/cfg.width))};
  });
  AnalyticalConst3D<double,double> one(1.), gas(cfg.gasDensity), zero(0.), rest(0.,0.,0.);
  AnalyticalConst3D<double,double> relaxation(tau), contactAngle(std::numbers::pi/3);
  AnalyticalIdentity3D<double,double> density(gas+(one-gas)*phi);
  ns.defineField<RHO>(all,density);
  ns.defineField<TAU_EFF>(all,relaxation);
  ns.defineField<SCALAR>(all,one);
  fields::set<EXTERNAL_FORCE>(ns,bulk,Vector<double,3>{cfg.acceleration(),0.,0.});
  phase.defineField<THETA>(geometry.getMaterialIndicator(2),contactAngle);
  phase.defineField<OLD_PHIU>(all,rest);
  ns.iniEquilibrium(all,zero,rest);
  phase.iniEquilibrium(all,phi,rest);
  ns.initialize();
  phase.initialize();
  ns.iniEquilibrium(all,zero,rest);
  phase.iniEquilibrium(all,phi,rest);
  ns.setStatisticsOff();
  phase.setStatisticsOff();
  const auto couple=[&]() {
    comm.communicate();
    phase.executePostProcessors(stage::PreCoupling());
    comm.communicate();
    coupling.apply();
  };
  couple();
  std::ofstream history("hydro.csv");
  history<<std::setprecision(17)<<"step,gas_volume,centre_x,mean_u,max_speed,min_phi,max_phi\n";
  auto& pb=phase.getBlock(0);
  for (int step=0;step<=cfg.steps;++step) {
    if (step) {
      ns.collideAndStream();
      phase.collideAndStream();
      couple();
    }
    if (step%cfg.every && step!=cfg.steps) continue;
    std::ofstream field;
    if (step==cfg.steps) field.open("hydro.bin",std::ios::binary);
    std::complex<double> moment{};
    double gasVolume=0.,sumU=0.,maxSpeed=0.,minPhi=1.,maxPhi=0.;
    for (int x=0;x<nx;++x) {
      const auto unit=std::polar(1.,2.*std::numbers::pi*x/nx);
      for (int y=1;y<=n;++y) for (int z=1;z<=n;++z) {
        auto cell=pb.get(x,y,z);
        const double value=cell.computeRho();
        const auto u=cell.getField<VELOCITY>();
        if (!std::isfinite(value) || !std::isfinite(norm(u)))
          throw std::runtime_error("Nonfinite phase or momentum field");
        gasVolume+=1.-value;
        moment+=(1.-value)*unit;
        sumU+=u[0];
        maxSpeed=std::max(maxSpeed,norm(u));
        minPhi=std::min(minPhi,value);
        maxPhi=std::max(maxPhi,value);
        if (step==cfg.steps) {
          const std::array<double,4> record{value,u[0],u[1],u[2]};
          field.write(reinterpret_cast<const char*>(record.data()),sizeof(record));
        }
      }
    }
    history<<step<<','<<gasVolume<<','<<std::arg(moment)*nx/(2.*std::numbers::pi)
           <<','<<sumU/(nx*n*n)<<','<<maxSpeed<<','<<minPhi<<','<<maxPhi<<'\n';
    history.flush();
    if (minPhi<-.25 || maxPhi>1.25 || maxSpeed>.25)
      throw std::runtime_error("Phase or lattice-speed limit exceeded");
  }
}
} // namespace carrier
