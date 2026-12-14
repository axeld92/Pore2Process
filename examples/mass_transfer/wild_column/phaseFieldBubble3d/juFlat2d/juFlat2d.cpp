/*  Lattice Boltzmann sample, written in C++, using the OpenLB
 *  library
 *
 *  Copyright (C) 2024 Tim Bingert, Michael Rennick
 *  E-mail contact: info@openlb.net
 *  The most recent release of OpenLB can be downloaded at
 *  <http://www.openlb.net/>
 *
 *  This program is free software; you can redistribute it and/or
 *  modify it under the terms of the GNU General Public License
 *  as published by the Free Software Foundation; either version 2
 *  of the License, or (at your option) any later version.
 *
 *  This program is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public
 *  License along with this program; if not, write to the Free
 *  Software Foundation, Inc., 51 Franklin Street, Fifth Floor,
 *  Boston, MA  02110-1301, USA.
 */

/* Stationary, periodic liquid slab from Ju et al., section 3.1.
 * Adapted from OpenLB's flatInterfaceEOC2d. All quantities are in lattice units.
 */

#include <olb.h>

#include <cmath>
#include <iomanip>
#include <stdexcept>

using namespace olb;
using namespace olb::descriptors;
using namespace olb::names;

using MyCase =
    Case<NavierStokes, Lattice<double, D2Q9<RHO, NABLARHO, FORCE, EXTERNAL_FORCE, BODY_FORCE, TAU_EFF>>, Component1,
         Lattice<double, D2Q9<FORCE, SOURCE, SOURCE_OLD, PHIWETTING, VELOCITY, STATISTIC, CHEM_POTENTIAL, BOUNDARY>>>;
using NSBulkDynamics = MultiPhaseIncompressibleBGKdynamics<MyCase::value_t, MyCase::descriptor_t>;
using PFBulkDynamics = WellBalancedCahnHilliardBGKdynamics<MyCase::value_t, MyCase::descriptor_t_of<Component1>>;
using MixtureRules   = LinearTauViscosity;
using Coupling       = WellBalancedCahnHilliardPostProcessor<MixtureRules>;

namespace olb::parameters {
struct RELAXATION_TIME_PF : public descriptors::FIELD_BASE<1> {};
} // namespace olb::parameters

Mesh<MyCase::value_t, MyCase::d> createMesh(MyCase::ParametersD& params)
{
  using T                     = MyCase::value_t;
  const auto           extent = params.get<parameters::DOMAIN_EXTENT>();
  IndicatorCuboid2D<T> cuboid({extent[0] - 1., extent[1] - 1.}, {0., 0.});
  Mesh<T, MyCase::d>   mesh(cuboid, 1., singleton::mpi().getSize());
  mesh.setOverlap(2);
  mesh.getCuboidDecomposition().setPeriodicity({true, true});
  return mesh;
}

void prepareGeometry(MyCase& myCase)
{
  auto& geometry = myCase.getGeometry();
  geometry.rename(0, 1);
  geometry.checkForErrors();
  geometry.print();
}

void prepareLattice(MyCase& myCase)
{
  using T            = MyCase::value_t;
  using NSDESCRIPTOR = MyCase::descriptor_t_of<NavierStokes>;

  auto&      params     = myCase.getParameters();
  auto&      geometry   = myCase.getGeometry();
  auto&      sLatticeNS = myCase.getLattice(NavierStokes {});
  auto&      sLatticePF = myCase.getLattice(Component1 {});
  const auto extent     = params.get<parameters::DOMAIN_EXTENT>();
  const T    tau        = params.get<parameters::LATTICE_RELAXATION_TIME>();
  const T    nu         = (tau - .5) / descriptors::invCs2<T, NSDESCRIPTOR>();
  sLatticeNS.setUnitConverter<UnitConverterFromResolutionAndRelaxationTime<T, NSDESCRIPTOR>>(
      static_cast<int>(extent[1]), tau, extent[1], 0., nu, 1.);
  sLatticePF.setUnitConverter(sLatticeNS.getUnitConverter());

  dynamics::set<NSBulkDynamics>(sLatticeNS, geometry, 1);
  dynamics::set<PFBulkDynamics>(sLatticePF, geometry, 1);
  sLatticePF.addPostProcessor<stage::PreCoupling>(meta::id<RhoWettingStatistics>());
  sLatticePF.addPostProcessor<stage::ChemPotCalc>(meta::id<ChemPotentialPhaseFieldProcessor>());

  auto& coupling =
      myCase.setCouplingOperator("Coupling", Coupling {}, NavierStokes {}, sLatticeNS, Component1 {}, sLatticePF);
  coupling.setParameter<MixtureRules::RHOS>(
      {params.get<parameters::RHO_VAPOR>(), params.get<parameters::RHO_LIQUID>()});
  coupling.setParameter<MixtureRules::TAUS>({tau, tau});
  sLatticeNS.setParameter<OMEGA>(1. / tau);
  sLatticePF.setParameter<OMEGA>(1. / params.get<parameters::RELAXATION_TIME_PF>());
  sLatticePF.setParameter<INTERFACE_WIDTH>(params.get<parameters::INTERFACE_WIDTH>());
  sLatticePF.setParameter<SCALAR>(params.get<parameters::SURFACE_TENSION>());
  sLatticePF.setParameter<ADDEND>(0.);

  auto& communicator = sLatticePF.getCommunicator(stage::PreCoupling());
  communicator.requestOverlap(1);
  communicator.requestField<STATISTIC>();
  communicator.requestField<PHIWETTING>();
  communicator.requestField<CHEM_POTENTIAL>();
  communicator.exchangeRequests();
}

void setInitialValues(MyCase& myCase)
{
  using T               = MyCase::value_t;
  auto&      params     = myCase.getParameters();
  auto&      sLatticeNS = myCase.getLattice(NavierStokes {});
  auto&      sLatticePF = myCase.getLattice(Component1 {});
  auto       bulk       = myCase.getGeometry().getMaterialIndicator(1);
  const auto extent     = params.get<parameters::DOMAIN_EXTENT>();
  const T    w          = params.get<parameters::INTERFACE_WIDTH>();

  // Zero x length makes the native profile independent of x.
  SmoothIndicatorFactoredCuboid2D<T, T> slab({extent[0] / 2., extent[1] / 2.}, 0., extent[1] / 2., w / 2., 0., {0., 0.},
                                             0., 1.);
  AnalyticalConst2D<T, T>               zero(0.);
  AnalyticalConst2D<T, T>               rest(0., 0.);
  AnalyticalConst2D<T, T>               rhoG(params.get<parameters::RHO_VAPOR>());
  AnalyticalConst2D<T, T>               rhoL(params.get<parameters::RHO_LIQUID>());
  AnalyticalConst2D<T, T>               tau(params.get<parameters::LATTICE_RELAXATION_TIME>());
  AnalyticalIdentity2D<T, T>            phi(zero + slab);
  AnalyticalIdentity2D<T, T>            rho(rhoG + (rhoL - rhoG) * phi);

  fields::set<RHO>(sLatticeNS, bulk, rho);
  fields::set<TAU_EFF>(sLatticeNS, bulk, tau);
  fields::set<EXTERNAL_FORCE>(sLatticeNS, bulk, rest);
  fields::set<BODY_FORCE>(sLatticeNS, bulk, rest);
  fields::set<CHEM_POTENTIAL>(sLatticePF, bulk, zero);
  fields::set<BOUNDARY>(sLatticePF, bulk, zero);
  fields::set<SOURCE>(sLatticePF, bulk, zero);
  fields::set<SOURCE_OLD>(sLatticePF, bulk, zero);
  momenta::setOrderParameter(sLatticePF, bulk, phi);
  momenta::setVelocity(sLatticePF, bulk, rest);
  sLatticePF.iniEquilibrium(bulk, phi, rest);
  momenta::setIncompressiblePressure(sLatticeNS, bulk, zero);
  momenta::setVelocity(sLatticeNS, bulk, rest);
  sLatticeNS.iniEquilibrium(bulk, zero, rest);
  sLatticeNS.initialize();
  sLatticePF.initialize();
}

void applyCoupling(MyCase& myCase)
{
  auto& sLatticePF = myCase.getLattice(Component1 {});
  sLatticePF.executePostProcessors(stage::PreCoupling());
  sLatticePF.getCommunicator(stage::PreCoupling()).communicate();
  sLatticePF.executePostProcessors(stage::ChemPotCalc());
  sLatticePF.getCommunicator(stage::PreCoupling()).communicate();
  myCase.getOperator("Coupling").apply();
}

bool getResults(MyCase& myCase, std::size_t iT)
{
  using T            = MyCase::value_t;
  using NSDESCRIPTOR = MyCase::descriptor_t_of<NavierStokes>;
  using PFDESCRIPTOR = MyCase::descriptor_t_of<Component1>;
  OstreamManager clout(std::cout, "getResults");
  auto&          geometry   = myCase.getGeometry();
  auto&          sLatticeNS = myCase.getLattice(NavierStokes {});
  auto&          sLatticePF = myCase.getLattice(Component1 {});

  SuperLatticeExternalScalarField2D<T, NSDESCRIPTOR, RHO>            rho(sLatticeNS);
  SuperLatticeExternalScalarField2D<T, PFDESCRIPTOR, CHEM_POTENTIAL> mu(sLatticePF);
  SuperLatticeDensity2D                                              phi(sLatticePF);
  SuperLatticeVelocity2D                                             velocity(sLatticeNS);
  SuperEuklidNorm2D                                                  speed(velocity);
  SuperIdentity2D<T, T>                                              rhoUSqr(rho * (speed * speed));
  SuperSum2D<T>                                                      sumEnergy(rhoUSqr, geometry, 1);
  SuperSum2D<T>                                                      sumPhi(phi, geometry, 1);
  SuperMin2D<T>                                                      minMu(mu, geometry, 1);
  // A spatially uniform chemical potential can have either sign.
  SuperConst2D<T, T>    minusOne(geometry, -1.);
  SuperIdentity2D<T, T> negativeMu(minusOne * mu);
  SuperMin2D<T>         minNegativeMu(negativeMu, geometry, 1);
  SuperMax2D<T>         maxSpeed(speed, geometry, 1);
  SuperMin2D<T>         minRho(rho, geometry, 1);

  int input[3] {};
  T   energy[2] {}, liquid[2] {}, low {}, negativeMuLow {}, peak {}, rhoMin {};
  sumEnergy(energy, input);
  sumPhi(liquid, input);
  minMu(&low, input);
  minNegativeMu(&negativeMuLow, input);
  maxSpeed(&peak, input);
  minRho(&rhoMin, input);
  clout << std::setprecision(15) << iT << " " << liquid[1] << " " << liquid[0] << " " << rhoMin << " " << low << " "
        << -negativeMuLow << " " << peak << " " << .5 * energy[0] << std::endl;
  return std::isfinite(energy[0]) && std::isfinite(liquid[0]) && std::isfinite(low) && std::isfinite(negativeMuLow) &&
         rhoMin > 0. && peak < .1;
}

bool simulate(MyCase& myCase)
{
  OstreamManager    clout(std::cout, "simulate");
  auto&             params     = myCase.getParameters();
  auto&             sLatticeNS = myCase.getLattice(NavierStokes {});
  auto&             sLatticePF = myCase.getLattice(Component1 {});
  const std::size_t iTmax      = params.get<parameters::MAX_LATTICE_T>();
  const std::size_t statIter   = params.get<parameters::LATTICE_STAT_ITER_T>();
  clout << "step cells liquid_cells min_rho min_mu max_mu peak_speed kinetic_energy" << std::endl;
  applyCoupling(myCase);
  if (!getResults(myCase, 0)) {
    return false;
  }
  for (std::size_t iT = 1; iT <= iTmax; ++iT) {
    sLatticeNS.collideAndStream();
    sLatticePF.collideAndStream();
    applyCoupling(myCase);
    if (iT == iTmax || (iT & (iT - 1)) == 0 || iT % statIter == 0 ||
        !std::isfinite(sLatticeNS.getStatistics().getAverageEnergy())) {
      if (!getResults(myCase, iT) || !std::isfinite(sLatticeNS.getStatistics().getAverageEnergy())) {
        return false;
      }
    }
  }
  return true;
}

int main(int argc, char* argv[])
{
  initialize(&argc, &argv);
  MyCase::ParametersD params;
  {
    using namespace olb::parameters;
    params.set<DOMAIN_EXTENT>({32., 128.});
    params.set<RHO_LIQUID>(10.);
    params.set<RHO_VAPOR>(1.);
    params.set<LATTICE_RELAXATION_TIME>(.8);
    params.set<RELAXATION_TIME_PF>(.8);
    params.set<parameters::INTERFACE_WIDTH>(4.);
    params.set<SURFACE_TENSION>(.005);
    params.set<MAX_LATTICE_T>(20000);
    params.set<LATTICE_STAT_ITER_T>(1000);
  }
  params.fromCLI(argc, argv);
  const auto extent = params.get<parameters::DOMAIN_EXTENT>();
  if (extent[0] < 2. || extent[1] < 4. * params.get<parameters::INTERFACE_WIDTH>() ||
      extent[0] != std::floor(extent[0]) || extent[1] != std::floor(extent[1]) ||
      params.get<parameters::LATTICE_STAT_ITER_T>() < 1 || params.get<parameters::INTERFACE_WIDTH>() <= 0. ||
      params.get<parameters::RELAXATION_TIME_PF>() <= .5 || params.get<parameters::LATTICE_RELAXATION_TIME>() <= .5 ||
      params.get<parameters::RHO_LIQUID>() <= 0. || params.get<parameters::RHO_VAPOR>() <= 0. ||
      params.get<parameters::SURFACE_TENSION>() < 0.) {
    throw std::invalid_argument("Invalid phase properties, dimensions or sampling interval");
  }
  Mesh   mesh = createMesh(params);
  MyCase myCase(params, mesh);
  prepareGeometry(myCase);
  prepareLattice(myCase);
  setInitialValues(myCase);
  return simulate(myCase) ? 0 : 1;
}
