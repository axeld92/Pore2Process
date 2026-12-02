// SPDX-License-Identifier: GPL-2.0-or-later
// Eulerian liquid strip. The two physical directions are x (flow) and y (normal).
#include <olb.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {
using namespace olb;
using namespace olb::descriptors;
using D = D3Q7<VELOCITY>;
using Film = Case<names::AdvectionDiffusion, Lattice<double,D>>;

constexpr int span = 3; // identical periodic planes, retained to use the original D3Q7 scalar
enum Material { liquid=1, wall=2, gas=3 };

struct Input {
  int nx, ny, steps, window, first, past;
  double diffusivity, courant, initial;
};

void run(const Input& p) {
  IndicatorCuboid3D<double> box({double(p.nx+1),double(p.ny+1),double(span-1)}, {0.,0.,0.});
  Mesh<double,3> mesh(box,1.,1);
  mesh.setOverlap(2);
  mesh.getCuboidDecomposition().setPeriodicity({false,false,true});
  Film::ParametersD parameters;
  Film model(parameters,mesh);
  auto& geometry = model.getGeometry();
  auto& material = geometry.getBlockGeometry(0);
  if (material.getNx()!=p.nx+2 || material.getNy()!=p.ny+2 || material.getNz()!=span)
    throw std::runtime_error("Unexpected mesh size");
  for (int x=0;x<=p.nx+1;++x) for (int y=0;y<=p.ny+1;++y) for (int z=0;z<span;++z) {
    const int region = (x==0 || x==p.nx+1 || y==p.ny+1) ? wall : (y==0 ? gas : liquid);
    material.set({x,y,z},region);
  }
  geometry.communicate();
  auto& lattice = model.getLattice(names::AdvectionDiffusion{});
  auto& block = lattice.getBlock(0);
  lattice.setUnitConverter<AdeUnitConverter<double,D>>(1.,1.,double(p.ny),1.,p.diffusivity,1.);
  dynamics::set<AdvectionDiffusionTRTdynamics>(lattice,geometry,liquid);
  dynamics::set<NoDynamics>(lattice,geometry,gas);
  boundary::set<boundary::BounceBack>(lattice,geometry,wall);
  lattice.setParameter<OMEGA>(1.);
  lattice.setParameter<collision::TRT::MAGIC>(.5*descriptors::invCs2<double,D>()*p.diffusivity);
  int toGas=0, toWall=0, upstream=0, downstream=0;
  for (int i=1;i<D::q;++i) {
    const auto c=descriptors::c<D>(i);
    if (c[1]==-1) toGas=i;
    if (c[1]==1) toWall=i;
    if (c[0]==-1) upstream=i;
    if (c[0]==1) downstream=i;
  }
  for (int x=1;x<=p.nx;++x) for (int z=0;z<span;++z) {
    LatticeR<3> pos{x,1,z};
    auto cell=block.get(pos);
    cell.setFieldComponent<BOUZIDI_DISTANCE>(toGas,.5);
    cell.setFieldComponent<BOUZIDI_ADE_DIRICHLET>(toGas,1.);
    block.addPostProcessor(typeid(stage::PostStream),pos,meta::id<BouzidiAdeDirichletPostProcessor>{});
  }
  AnalyticalConst3D<double,double> initial(p.initial), rest(0.,0.,0.);
  auto all=geometry.getMaterialIndicator({liquid,gas,wall});
  lattice.iniEquilibrium(all,initial,rest);
  lattice.initialize();
  // Initialization runs postprocessors. Restore the prescribed time-zero liquid
  // before measuring any oxygen crossing the interface.
  const std::array<double,3> zeroVelocity{};
  for (int x=1;x<=p.nx;++x) for (int y=1;y<=p.ny;++y) for (int z=0;z<span;++z) {
    auto cell=block.get(x,y,z);
    cell.iniEquilibrium(p.initial,zeroVelocity.data());
  }
  lattice.setStatisticsOff();
  const auto key=[&](int x,int y,int z) { return ((x-1)*p.ny+y-1)*span+z; };
  std::vector<double> before(std::size_t(p.nx)*p.ny*span), early(p.nx), late(p.nx);
  const int shift=int(std::floor(p.courant));
  const double remainder=p.courant-shift;
  const auto sample=[&](int x,int y,int z) {
    return x<1 ? p.initial : before[key(x,y,z)];
  };
  const auto packet=[&](int x,int y,int z,int i) {
    return block.get(x,y,z)[i]+descriptors::t<double,D>(i);
  };
  const int back=descriptors::opposite<D>(toGas);
  std::ofstream history("history.csv"), flux("flux.csv"), profiles("transects.csv");
  history<<std::setprecision(17)<<"step,mass,wall_packets,gas_added,in_advective,out_advective,band_gas_per_face,min_c,max_c\n";
  flux<<std::setprecision(17)<<"x,previous_gas_per_face_step,final_gas_per_face_step\n";
  profiles<<std::setprecision(17)<<"x,y,c\n";
  long double cumulativeGas=0., cumulativeIn=0., cumulativeOut=0.;
  for (int step=0;step<=p.steps;++step) {
    if (step) lattice.collideAndStream();
    long double wallInventory=0., mass=0., gasStep=0., band=0., outflow=0.;
    double low=std::numeric_limits<double>::infinity(), high=-low;
    // Each molecular source is an actual returning minus outgoing population.
    // Full-way solid reflection stores the last outgoing packet for one step.
    for (int x=1;x<=p.nx;++x) for (int z=0;z<span;++z) {
      wallInventory+=packet(x,p.ny+1,z,toWall);
      if (step) {
        const double added=packet(x,1,z,back)-packet(x,0,z,toGas);
        gasStep+=added;
        if (x>p.first && x<=p.past) band+=added;
        if (step>p.steps-p.window) late[x-1]+=added;
        else if (step>p.steps-2*p.window) early[x-1]+=added;
      }
    }
    for (int y=1;y<=p.ny;++y) for (int z=0;z<span;++z)
      wallInventory+=packet(0,y,z,upstream)+packet(p.nx+1,y,z,downstream);

    for (int x=1;x<=p.nx;++x) for (int y=1;y<=p.ny;++y) for (int z=0;z<span;++z) {
      const double value=block.get(x,y,z).computeRho();
      if (!std::isfinite(value)) throw std::runtime_error("Nonfinite molecular concentration");
      before[key(x,y,z)]=value;
      low=std::min(low,value);
      high=std::max(high,value);
    }
    // The swept upstream volumes are exact for translation of a piecewise constant field.
    // Sum outlet volumes independently before overwriting the corresponding concentrations.
    if (step) {
      for (int x=p.nx-shift+1;x<=p.nx;++x)
        for (int y=1;y<=p.ny;++y) for (int z=0;z<span;++z) outflow+=sample(x,y,z);
      for (int y=1;y<=p.ny;++y) for (int z=0;z<span;++z)
        outflow+=remainder*sample(p.nx-shift,y,z);
    }
    for (int x=1;x<=p.nx;++x) for (int y=1;y<=p.ny;++y) for (int z=0;z<span;++z) {
      auto cell=block.get(x,y,z);
      if (step) {
        const double advected=(1.-remainder)*sample(x-shift,y,z)+remainder*sample(x-shift-1,y,z);
        // Store only the conservative mass increment. This leaves streams already counted at the gas intact.
        cell[0]+=advected-before[key(x,y,z)];
      }
      const double value=cell.computeRho();
      if (!std::isfinite(value)) throw std::runtime_error("Nonfinite advected concentration");
      low=std::min(low,value);
      high=std::max(high,value);
      mass+=value;
    }
    cumulativeGas+=gasStep;
    cumulativeOut+=outflow;
    if (step) cumulativeIn+=p.courant*p.ny*span*p.initial;
    history<<step<<','<<double(mass)<<','<<double(wallInventory)<<','<<double(cumulativeGas)<<','
           <<double(cumulativeIn)<<','<<double(cumulativeOut)<<','<<double(band/((p.past-p.first)*span))
           <<','<<low<<','<<high<<'\n';
  }
  for (int x=1;x<=p.nx;++x)
    flux<<x<<','<<early[x-1]/(span*p.window)<<','<<late[x-1]/(span*p.window)<<'\n';
  for (int x : {p.first+1,(p.first+p.past)/2+1,p.past})
    for (int y=1;y<=p.ny;++y) {
      double sum=0.;
      for (int z=0;z<span;++z) sum+=block.get(x,y,z).computeRho();
      profiles<<x<<','<<y<<','<<sum/span<<'\n';
    }
}
} // namespace

int main(int argc,char* argv[]) {
  olb::initialize(&argc,&argv);
  try {
    if (argc!=10) throw std::invalid_argument("Expected nx ny D_lattice Udt/dx steps window first_face past_face initial");
    const Input p{std::stoi(argv[1]),std::stoi(argv[2]),std::stoi(argv[5]),std::stoi(argv[6]),
                  std::stoi(argv[7]),std::stoi(argv[8]),std::stod(argv[3]),std::stod(argv[4]),std::stod(argv[9])};
    if (p.nx<8 || p.ny<2 || p.steps<2*p.window || p.window<1 || p.first<1 ||
        p.first>=p.past || p.past>=p.nx || !(p.courant>0 && p.courant<p.nx) ||
        !(p.diffusivity>0 && p.diffusivity<.3) || !(p.initial>=0 && p.initial<=1))
      throw std::invalid_argument("Invalid physical strip parameters");
    run(p);
  } catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
  }
}
