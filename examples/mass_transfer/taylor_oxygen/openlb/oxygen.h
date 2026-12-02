// SPDX-License-Identifier: GPL-2.0-or-later
#pragma once
#include <olb.h>
#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <vector>
#include <optional>
#include "advection.h"

namespace oxygen {
using namespace olb;
using namespace olb::descriptors;
using D = D3Q7<VELOCITY>;
using Model = Case<names::AdvectionDiffusion, Lattice<double,D>>;

// One periodic unit cell, or two mirrored films between saturated gas faces.
// A carrier record contains liquid fraction and three bubble-frame velocities,
// all at the centre of a fluid voxel. Velocities are in scalar lattice units.
struct Domain {
  int n, nx, ny, nz;
  bool film;
  std::vector<std::array<double,4>> carrier;

  explicit Domain(int resolution, bool planar)
    : n(resolution), nx(planar ? 2*n+2 : 4*n), ny(planar ? 3 : n+2),
      nz(ny), film(planar) {
    if (!film) {
      carrier.resize(std::size_t(nx)*n*n);
      std::ifstream in("carrier.bin", std::ios::binary);
      if (!in.read(reinterpret_cast<char*>(carrier.data()), carrier.size()*sizeof(carrier[0]))
          || in.peek()!=std::char_traits<char>::eof())
        throw std::runtime_error("Wrong carrier.bin size");
    }
  }
  LatticeR<3> wrap(LatticeR<3> p) const {
    if (!film) p[0] = (p[0]+nx)%nx;
    else {
      p[1] = (p[1]+ny)%ny;
      p[2] = (p[2]+nz)%nz;
    }
    return p;
  }
  std::array<double,4> state(LatticeR<3> p) const {
    p = wrap(p);
    if (film) return {double(p[0]>0 && p[0]<nx-1),0.,0.,0.};
    if (p[1]<1 || p[1]>n || p[2]<1 || p[2]>n) return {1.,0.,0.,0.};
    return carrier[(std::size_t(p[0])*n+p[1]-1)*n+p[2]-1];
  }
  int material(LatticeR<3> p) const {
    p = wrap(p);
    if (!film && (p[1]<1 || p[1]>n || p[2]<1 || p[2]>n)) return 2;
    return state(p)[0] > 0.5 ? 1 : 3;
  }
};

struct BoundaryLink { LatticeR<3> liquid, exterior; int pop; bool gas; };

inline void run(const Domain& domain, double diffusivity, int steps, int interval, double initial,
                bool projected) {
  IndicatorCuboid3D<double> box({double(domain.nx-1),double(domain.ny-1),double(domain.nz-1)},
                                {0.,0.,0.});
  Mesh<double,3> mesh(box,1.,1);
  mesh.setOverlap(2);
  mesh.getCuboidDecomposition().setPeriodicity({!domain.film,domain.film,domain.film});
  Model::ParametersD parameters;
  Model model(parameters,mesh);
  auto& geometry = model.getGeometry();
  auto& g = geometry.getBlockGeometry(0);
  auto& lattice = model.getLattice(names::AdvectionDiffusion{});
  auto& block = lattice.getBlock(0);
  if (g.getNx()!=domain.nx || g.getNy()!=domain.ny || g.getNz()!=domain.nz)
    throw std::runtime_error("Unexpected oxygen mesh");

  std::vector<LatticeR<3>> liquid;
  std::vector<BoundaryLink> links;
  for (int x=0; x<domain.nx; ++x)
    for (int y=0; y<domain.ny; ++y)
      for (int z=0; z<domain.nz; ++z) {
        LatticeR<3> p{x,y,z};
        const int material = domain.material(p);
        g.set(p,material);
        if (material==1) liquid.push_back(p);
      }
  geometry.communicate();
  lattice.setUnitConverter<AdeUnitConverter<double,D>>(1.,1.,double(domain.n),1.,diffusivity,1.);
  dynamics::set<AdvectionDiffusionTRTdynamics>(lattice,geometry,1);
  dynamics::set<NoDynamics>(lattice,geometry,3);
  if (!domain.film) boundary::set<boundary::BounceBack>(lattice,geometry,2);
  lattice.setParameter<OMEGA>(1.); // even relaxation time = 1; odd mode sets molecular D.
  lattice.setParameter<collision::TRT::MAGIC>(0.5*descriptors::invCs2<double,D>()*diffusivity);

  // Register OpenLB's interpolated ADE Dirichlet operator at the measured
  // phase-field mid-surface. Its scalar value is Henry saturation, scaled to 1.
  // Each solid duct wall has stock full-way zero-flux reflection.
  for (auto p : liquid) {
    auto cell = block.get(p);
    bool touchesGas = false;
    for (int i=1; i<D::q; ++i) {
      const auto c = descriptors::c<D>(i);
      const auto other = domain.wrap(p+c);
      const int m = domain.material(other);
      if (m==1) continue;
      links.push_back({p,other,i,m==3});
      if (m!=3) continue;
      double q = 0.5;
      if (!domain.film && domain.material(p-c)==1) {
        const double phi = domain.state(p)[0];
        q = (phi-0.5)/(phi-domain.state(other)[0]);
      }
      cell.setFieldComponent<BOUZIDI_DISTANCE>(i,q);
      cell.setFieldComponent<BOUZIDI_ADE_DIRICHLET>(i,1.);
      touchesGas = true;
    }
    if (touchesGas)
      block.addPostProcessor(typeid(stage::PostStream),p,meta::id<BouzidiAdeDirichletPostProcessor>{});
  }
  AnalyticalConst3D<double,double> level(initial), rest(0.,0.,0.);
  auto all = geometry.getMaterialIndicator({1,2,3});
  lattice.iniEquilibrium(all,level,rest);
  lattice.initialize();
  for (auto p : liquid) {
    auto s = domain.state(p);
    Vector<double,3> u{0.,0.,0.};
    if (!projected) u={s[1],s[2],s[3]};
    auto cell = block.get(p);
    cell.setField<VELOCITY>(u);
    cell.iniEquilibrium(initial,u.data());
  }
  lattice.setStatisticsOff();
  std::optional<FaceAdvection> transport;
  if (projected) transport.emplace(domain,liquid);
  std::ofstream out("oxygen.csv");
  out << std::setprecision(17)
      << "step,liquid_cells,mass,wall_in_flight,gas_supply,min_c,max_c\n";
  double supplied = 0.;
  for (int step=0; step<=steps; ++step) {
    if (step) {
      lattice.collideAndStream();
      if (transport) transport->apply(block,liquid);
    }
    double wall = 0.;
    for (const auto& link : links) {
      const double leaving = block.get(link.exterior)[link.pop] + descriptors::t<double,D>(link.pop);
      if (link.gas) {
        const int opp = descriptors::opposite<D>(link.pop);
        if (step) supplied += block.get(link.liquid)[opp] + descriptors::t<double,D>(opp) - leaving;
      } else {
        wall += leaving; // the packet waits one step before stock wall reflection
      }
    }
    if (step%interval && step!=steps && step!=steps/2) continue;
    double mass = 0., low = 1e100, high = -1e100;
    for (auto p : liquid) {
      const double c = block.get(p).computeRho();
      if (!std::isfinite(c)) throw std::runtime_error("Nonfinite oxygen concentration");
      mass += c;
      low = std::min(low,c);
      high = std::max(high,c);
    }
    out << step << ',' << liquid.size() << ',' << mass << ',' << wall << ',' << supplied
        << ',' << low << ',' << high << '\n';
  }
  if (!domain.film) {
    std::ofstream section("section.bin",std::ios::binary);
    for (int x=0;x<domain.nx;++x) for (int y=1;y<=domain.n;++y) {
      LatticeR<3> p{x,y,domain.n/2+1};
      const double c=domain.material(p)==1 ? block.get(p).computeRho()
                                            : std::numeric_limits<double>::quiet_NaN();
      section.write(reinterpret_cast<const char*>(&c),sizeof(c));
    }
  }
}
} // namespace oxygen
