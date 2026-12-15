/*  Lattice Boltzmann sample, written in C++, using the OpenLB
 *  library
 *
 *  Copyright (C) 2024 Michael Rennick, Tim Bingert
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

/* phaseFieldBubble3d.cpp
 * Stationary or buoyancy-driven air bubble, or planar water slab, in a periodic box. Adapted from the OpenLB
 * contactAngle3d, flatInterfaceEOC2d and bubbleChannel2d examples.
 * No terminal speed or drag law is supplied.
 */

#include <olb.h>

#include <cmath>
#include <iomanip>
#include <stdexcept>

using namespace olb;
using namespace olb::descriptors;
using namespace olb::names;

// === Step 1: Declarations ===
using MyCase = Case<
    NavierStokes, Lattice<double, D3Q19<RHO, NABLARHO, FORCE, EXTERNAL_FORCE, BODY_FORCE, TAU_EFF, SCALAR>>, Component1,
    Lattice<double,
            D3Q19<FORCE, SOURCE, SOURCE_OLD, PHIWETTING, VELOCITY, OLD_PHIU, STATISTIC, CHEM_POTENTIAL, BOUNDARY>>>;

using NSBulkDynamics        = MultiPhaseIncompressibleTRTdynamics<MyCase::value_t, MyCase::descriptor_t>;
using NSInterfaceDynamics   = MultiPhaseIncompressibleInterfaceTRTdynamics<MyCase::value_t, MyCase::descriptor_t>;
using NSRegularizedDynamics = MultiPhaseIncompressibleRLBdynamics<MyCase::value_t, MyCase::descriptor_t>;
using CHBulkDynamics        = WellBalancedCahnHilliardBGKdynamics<MyCase::value_t, MyCase::descriptor_t_of<Component1>>;
using ACBulkDynamics        = ConservativePhaseFieldBGKdynamics<MyCase::value_t, MyCase::descriptor_t_of<Component1>>;
using MixtureRules          = LinearTauViscosity;
using Coupling              = WellBalancedCahnHilliardPostProcessor<MixtureRules>;

namespace olb::parameters {

struct USE_INTERFACE_TRT : public descriptors::TYPED_FIELD_BASE<bool, 1> {};
struct USE_RLB : public descriptors::TYPED_FIELD_BASE<bool, 1> {};
struct MATCH_INITIAL_VOLUME : public descriptors::TYPED_FIELD_BASE<bool, 1> {};
struct INITIALIZE_CAPILLARY_PRESSURE : public descriptors::TYPED_FIELD_BASE<bool, 1> {};
struct FLAT_INTERFACE : public descriptors::TYPED_FIELD_BASE<bool, 1> {};
struct USE_ALLEN_CAHN : public descriptors::TYPED_FIELD_BASE<bool, 1> {};
struct USE_LIANG_SINGLE : public descriptors::TYPED_FIELD_BASE<bool, 1> {};
struct PHASE_ONLY : public descriptors::TYPED_FIELD_BASE<bool, 1> {};
struct INTERFACE_SHIFT : public descriptors::FIELD_BASE<1> {};
struct PHASE_RELAXATION_STEPS : public descriptors::TYPED_FIELD_BASE<std::size_t, 1> {};
struct RELAXATION_TIME_PF : public descriptors::FIELD_BASE<1> {};

} // namespace olb::parameters

namespace olb {

// The periodic pressure gradient supports the mean weight. LiangPostProcessor
// reads EXTERNAL_FORCE as an acceleration and adds the capillary force itself.
struct PeriodicBuoyancy {
  static constexpr OperatorScope scope = OperatorScope::PerCellWithParameters;
  struct MEAN_RHO : public descriptors::FIELD_BASE<1> {};
  using parameters = meta::list<LinearTauViscosity::RHOS, MEAN_RHO, olb::parameters::GRAVITY>;

  int getPriority() const { return 0; }

  template <typename CELL, typename PARAMETERS>
  void apply(CELL& cells, PARAMETERS& parameters) any_platform
  {
    using V = typename CELL::template value_t<names::NavierStokes>::value_t;

    auto&      cellNS  = cells.template get<names::NavierStokes>();
    auto&      cellPF  = cells.template get<names::Component1>();
    const V    phi     = cellPF.template getFieldComponent<descriptors::STATISTIC>(0);
    const V    rho     = LinearTauViscosity().computeRho(phi, parameters);
    const V    meanRho = parameters.template get<MEAN_RHO>();
    const auto gravity = parameters.template get<olb::parameters::GRAVITY>();
    cellNS.template setField<descriptors::EXTERNAL_FORCE>(gravity * ((rho - meanRho) / rho));
  }
};

} // namespace olb

Mesh<MyCase::value_t, MyCase::d> createMesh(MyCase::ParametersD& params)
{
  using T = MyCase::value_t;

  const T      diameter = params.get<parameters::PHYS_CHAR_LENGTH>();
  const T      dx       = diameter / params.get<parameters::RESOLUTION>();
  const T      side     = params.get<parameters::DOMAIN_L>() * diameter;
  Vector<T, 3> extent {side - dx, side - dx, side - dx};
  if (params.get<parameters::FLAT_INTERFACE>()) {
    const auto nodes = params.get<parameters::DOMAIN_EXTENT>();
    for (unsigned i = 0; i < MyCase::d; ++i) {
      extent[i] = (nodes[i] - 1.) * dx;
    }
  }
  IndicatorCuboid3D<T> cuboid(extent, {0., 0., 0.});

  Mesh<T, MyCase::d> mesh(cuboid, dx, singleton::mpi().getSize());
  mesh.setOverlap(params.get<parameters::OVERLAP>());
  mesh.getCuboidDecomposition().setPeriodicity({true, true, true});
  return mesh;
}

void prepareGeometry(MyCase& myCase)
{
  OstreamManager clout(std::cout, "prepareGeometry");
  clout << "Prepare geometry ..." << std::endl;

  auto& geometry = myCase.getGeometry();
  geometry.rename(0, 1);
  geometry.checkForErrors();
  geometry.print();

  clout << "Prepare geometry ... OK" << std::endl;
}

void prepareLattice(MyCase& myCase)
{
  using T            = MyCase::value_t;
  using NSDESCRIPTOR = MyCase::descriptor_t_of<NavierStokes>;

  OstreamManager clout(std::cout, "prepareLattice");
  auto&          params     = myCase.getParameters();
  auto&          geometry   = myCase.getGeometry();
  auto&          sLatticeNS = myCase.getLattice(NavierStokes {});
  auto&          sLatticePF = myCase.getLattice(Component1 {});

  const T rhoL = params.get<parameters::RHO_LIQUID>();
  const T rhoG = params.get<parameters::RHO_VAPOR>();
  sLatticeNS.setUnitConverter<MultiPhaseUnitConverterFromRelaxationTime<T, NSDESCRIPTOR>>(
      params.get<parameters::RESOLUTION>(), params.get<parameters::LATTICE_RELAXATION_TIME>(), 1.,
      params.get<parameters::PHYS_CHAR_LENGTH>(), params.get<parameters::NU_LIQUID>(), rhoL);
  const auto& converter = sLatticeNS.getUnitConverter();
  converter.print();
  sLatticePF.setUnitConverter(converter);

  const T tauL  = converter.getLatticeRelaxationTime();
  const T tauG  = converter.computeRelaxationTimefromPhysViscosity(params.get<parameters::NU_VAPOR>());
  const T sigma = converter.computeLatticeSurfaceTension(params.get<parameters::SURFACE_TENSION>());
  clout << "Lattice surface tension = " << sigma << ", tau liquid = " << tauL << ", tau gas = " << tauG << std::endl;

  if (params.get<parameters::USE_RLB>()) {
    dynamics::set<NSRegularizedDynamics>(sLatticeNS, geometry, 1);
  }
  else if (params.get<parameters::USE_INTERFACE_TRT>()) {
    dynamics::set<NSInterfaceDynamics>(sLatticeNS, geometry, 1);
    sLatticeNS.setParameter<collision::ITRT::TAU_MINUS>(params.get<collision::ITRT::TAU_MINUS>());
    // Maximum gradient of the initial tanh profile in lattice units.
    sLatticeNS.setParameter<collision::ITRT::MAXNABLARHO>((1. - rhoG / rhoL) /
                                                          params.get<parameters::INTERFACE_WIDTH>());
  }
  else {
    dynamics::set<NSBulkDynamics>(sLatticeNS, geometry, 1);
    sLatticeNS.setParameter<collision::TRT::MAGIC>((tauL - 0.5) * (1.6 - 0.5));
  }
  if (params.get<parameters::USE_ALLEN_CAHN>()) {
    dynamics::set<ACBulkDynamics>(sLatticePF, geometry, 1);
    if (params.get<parameters::USE_LIANG_SINGLE>()) {
      sLatticePF.addPostProcessor<stage::PostCoupling>(meta::id<LiangSinglePostProcessor>());
    }
    else {
      auto& coupling = myCase.setCouplingOperator("Coupling", LiangPostProcessor {}, NavierStokes {}, sLatticeNS,
                                                  Component1 {}, sLatticePF);
      coupling.setParameter<LiangPostProcessor::RHOS>({rhoG / rhoL, 1.});
      coupling.setParameter<LiangPostProcessor::TAUS>({tauG, tauL});
      coupling.setParameter<LiangPostProcessor::SIGMA>(sigma);
      coupling.setParameter<LiangPostProcessor::W>(params.get<parameters::INTERFACE_WIDTH>());
      coupling.setParameter<LiangPostProcessor::SWITCH>(params.get<parameters::PHASE_ONLY>() ? 0. : 1.);
    }
  }
  else {
    dynamics::set<CHBulkDynamics>(sLatticePF, geometry, 1);
    auto& coupling =
        myCase.setCouplingOperator("Coupling", Coupling {}, NavierStokes {}, sLatticeNS, Component1 {}, sLatticePF);
    coupling.setParameter<MixtureRules::RHOS>({rhoG / rhoL, 1.});
    coupling.setParameter<MixtureRules::TAUS>({tauG, tauL});
  }
  sLatticePF.addPostProcessor<stage::PreCoupling>(meta::id<RhoWettingStatistics>());
  sLatticePF.addPostProcessor<stage::ChemPotCalc>(meta::id<ChemPotentialPhaseFieldProcessor>());

  sLatticeNS.setParameter<OMEGA>(1. / tauL);
  sLatticePF.setParameter<OMEGA>(1. / params.get<parameters::RELAXATION_TIME_PF>());
  sLatticePF.setParameter<INTERFACE_WIDTH>(params.get<parameters::INTERFACE_WIDTH>());
  sLatticePF.setParameter<SCALAR>(sigma);
  sLatticePF.setParameter<ADDEND>(params.get<descriptors::ADDEND>());

  auto& communicator = sLatticePF.getCommunicator(stage::PreCoupling());
  communicator.requestOverlap(1);
  communicator.requestField<STATISTIC>();
  communicator.requestField<PHIWETTING>();
  communicator.requestField<CHEM_POTENTIAL>();
  communicator.exchangeRequests();
}

void updatePhaseField(MyCase& myCase)
{
  auto& sLatticePF = myCase.getLattice(Component1 {});
  sLatticePF.executePostProcessors(stage::PreCoupling());
  sLatticePF.getCommunicator(stage::PreCoupling()).communicate();
  if (!myCase.getParameters().get<parameters::USE_ALLEN_CAHN>()) {
    sLatticePF.executePostProcessors(stage::ChemPotCalc());
    sLatticePF.getCommunicator(stage::PreCoupling()).communicate();
  }
}

void setInitialValues(MyCase& myCase)
{
  using T            = MyCase::value_t;
  using PFDESCRIPTOR = MyCase::descriptor_t_of<Component1>;

  auto&       params     = myCase.getParameters();
  auto&       sLatticeNS = myCase.getLattice(NavierStokes {});
  auto&       sLatticePF = myCase.getLattice(Component1 {});
  const auto& converter  = sLatticeNS.getUnitConverter();
  auto        bulk       = myCase.getGeometry().getMaterialIndicator(1);

  const T diameter = params.get<parameters::PHYS_CHAR_LENGTH>();
  const T centre   = (params.get<parameters::DOMAIN_L>() * diameter - converter.getPhysDeltaX()) / 2.;
  const T width    = params.get<parameters::INTERFACE_WIDTH>() * converter.getPhysDeltaX();

  // For a diffuse sphere the half-height radius and the volume-equivalent
  // radius differ. Match the integral once, before initializing either lattice.
  T radius = diameter / 2.;
  if (params.get<parameters::MATCH_INITIAL_VOLUME>()) {
    const T                target = M_PI / 6. * util::pow(diameter / converter.getPhysDeltaX(), 3);
    util::BisectStepper<T> search(radius);
    for (unsigned i = 0; !search.hasConverged(1.e-8); ++i) {
      if (radius <= 0. || radius > diameter || i >= 48) {
        throw std::runtime_error("Unable to match the initial gas volume at this interface width");
      }
      SphericalInterface3D<T>                         trial({centre, centre, centre}, radius, width, 1., true);
      SuperLatticeFfromAnalyticalF3D<T, PFDESCRIPTOR> liquid(trial, sLatticePF);
      SuperSum3D<T>                                   sumPhi(liquid, myCase.getGeometry(), 1);
      T                                               sum[2] {};
      int                                             input[4] {};
      sumPhi(sum, input);
      radius = search.getVal(sum[1] - sum[0] < target);
    }
    OstreamManager clout(std::cout, "setInitialValues");
    clout << std::setprecision(12) << "Initial half-height radius (m) = " << radius << std::endl;
  }

  // Ju et al., section 3.1. Two parallel interfaces bound the central liquid slab.
  const bool              flat   = params.get<parameters::FLAT_INTERFACE>();
  const T                 height = params.get<parameters::DOMAIN_EXTENT>()[1] * converter.getPhysDeltaX();
  const T                 shift  = params.get<parameters::INTERFACE_SHIFT>() * converter.getPhysDeltaX();
  SphericalInterface3D<T> sphere({centre, centre, centre}, radius, width, 1., true);
  PlanarInterface3D<T>    slab({0., .5 * height + shift, 0.}, {0., .25 * height, 0.}, width, 1.);
  AnalyticalF3D<T, T>& phi = flat ? static_cast<AnalyticalF3D<T, T>&>(slab) : static_cast<AnalyticalF3D<T, T>&>(sphere);
  AnalyticalConst3D<T, T>    zero(0.);
  AnalyticalConst3D<T, T>    one(1.);
  AnalyticalConst3D<T, T>    rest(0., 0., 0.);
  AnalyticalConst3D<T, T>    rhoG(params.get<parameters::RHO_VAPOR>() / params.get<parameters::RHO_LIQUID>());
  AnalyticalConst3D<T, T>    tauG(converter.computeRelaxationTimefromPhysViscosity(params.get<parameters::NU_VAPOR>()));
  AnalyticalConst3D<T, T>    tauL(converter.getLatticeRelaxationTime());
  AnalyticalIdentity3D<T, T> rho(rhoG + (one - rhoG) * phi);
  AnalyticalIdentity3D<T, T> tau(tauG + (tauL - tauG) * phi);

  fields::set<SCALAR>(sLatticeNS, bulk, one);
  fields::set<FORCE>(sLatticePF, bulk, rest);
  fields::set<OLD_PHIU>(sLatticePF, bulk, rest);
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

  if (params.get<parameters::INITIALIZE_CAPILLARY_PRESSURE>()) {
    LaplacePressure3D<T>    laplace({centre, centre, centre}, radius, width,
                                    flat ? 0. : params.get<parameters::SURFACE_TENSION>());
    AnalyticalConst3D<T, T> pressureScale(converter.getConversionFactorPressure());
    // Liang uses mu grad(phi) directly. Only -phi grad(mu) needs the pressure shift.
    const bool allenCahn = params.get<parameters::USE_ALLEN_CAHN>();
    if (!allenCahn) {
      updatePhaseField(myCase);
    }
    SuperLatticeExternalScalarField3D<T, PFDESCRIPTOR, CHEM_POTENTIAL> chemicalPotential(sLatticePF);
    AnalyticalFfromSuperF3D<T, T>                                      mu(chemicalPotential, false, false);
    AnalyticalF3D<T, T>&                                               pressure =
        allenCahn ? static_cast<AnalyticalF3D<T, T>&>(laplace) : laplace - pressureScale * (phi * mu);
    AnalyticalIdentity3D<T, T> latticePressure(pressure / pressureScale);
    momenta::setIncompressiblePressure(sLatticeNS, bulk, pressure);
    momenta::setVelocity(sLatticeNS, bulk, rest);
    sLatticeNS.iniEquilibrium(bulk, latticePressure, rest);
  }
  else {
    momenta::setIncompressiblePressure(sLatticeNS, bulk, zero);
    momenta::setVelocity(sLatticeNS, bulk, rest);
    sLatticeNS.iniEquilibrium(bulk, zero, rest);
  }
  sLatticeNS.initialize();
  sLatticePF.initialize();

  // Optional flat-interface control. Relax the phase field at rest before
  // the first coupling of a two-lattice run.
  const auto steps = params.get<parameters::PHASE_RELAXATION_STEPS>();
  for (std::size_t iT = 0; iT < steps; ++iT) {
    updatePhaseField(myCase);
    sLatticePF.collideAndStream();
  }
}

void applyPhaseCoupling(MyCase& myCase)
{
  // Allen-Cahn needs the normal-dependent flux even at zero velocity.
  auto& params = myCase.getParameters();
  if (params.get<parameters::USE_LIANG_SINGLE>()) {
    myCase.getLattice(Component1 {}).executePostProcessors(stage::PostCoupling());
  }
  else if (params.get<parameters::USE_ALLEN_CAHN>() || !params.get<parameters::PHASE_ONLY>()) {
    myCase.getOperator("Coupling").apply();
  }
}

// The two phase-weighted means remain defined when the interface crosses
// the periodic boundary. A fixed central probe would sample the wake.
bool getRiseResults(MyCase& myCase, std::size_t iT, MyCase::value_t gravity)
{
  using T            = MyCase::value_t;
  using NSDESCRIPTOR = MyCase::descriptor_t_of<NavierStokes>;
  using PFDESCRIPTOR = MyCase::descriptor_t_of<Component1>;

  auto&       sLatticeNS = myCase.getLattice(NavierStokes {});
  auto&       sLatticePF = myCase.getLattice(Component1 {});
  auto&       geometry   = myCase.getGeometry();
  const auto& converter  = sLatticeNS.getUnitConverter();

  SuperLatticeDensity3D                                       phi(sLatticePF);
  SuperLatticePhysVelocity3D                                  velocity(sLatticeNS, converter);
  SuperLatticeExternalScalarField3D<T, NSDESCRIPTOR, RHO>     rho(sLatticeNS);
  SuperLatticeField3D<T, NSDESCRIPTOR, EXTERNAL_FORCE>        external(sLatticeNS);
  SuperIdentity3D<T, T>                                       waterFlux(phi * velocity);
  SuperIdentity3D<T, T>                                       bodyForce(rho * external);
  SuperEuklidNorm3D<T>                                        speed(velocity);
  SuperSum3D<T>                                               sumPhi(phi, geometry, 1);
  SuperSum3D<T>                                               sumWater(waterFlux, geometry, 1);
  SuperSum3D<T>                                               sumFlow(velocity, geometry, 1);
  SuperSum3D<T>                                               sumForce(bodyForce, geometry, 1);
  SuperMin3D<T>                                               minRho(rho, geometry, 1);
  SuperMin3D<T>                                               minPhi(phi, geometry, 1);
  SuperMax3D<T>                                               maxPhi(phi, geometry, 1);
  SuperMax3D<T>                                               maxSpeed(speed, geometry, 1);
  SuperIndicatorFieldThreshold3D<T, PFDESCRIPTOR, PHIWETTING> gasRegion(geometry, sLatticePF, {1}, 0.5, "lower");
  SuperAverage3D<T>                                           gasVelocity(velocity, gasRegion);

  int input[4] {};
  T   liquid[2] {}, water[4] {}, flow[4] {}, force[4] {}, inside[4] {};
  T   low {}, high {}, density {}, peak {};
  sumPhi(liquid, input);
  sumWater(water, input);
  sumFlow(flow, input);
  sumForce(force, input);
  minRho(&density, input);
  minPhi(&low, input);
  maxPhi(&high, input);
  maxSpeed(&peak, input);
  gasVelocity(inside, input);

  const T        gas      = liquid[1] - liquid[0];
  const T        uzGas    = (flow[2] - water[2]) / gas;
  const T        uzLiquid = water[2] / liquid[0];
  OstreamManager clout(std::cout, "rise");
  clout << std::setprecision(12) << iT << " " << converter.getPhysTime(iT) << " " << gravity << " " << liquid[1] << " "
        << gas << " " << inside[3] << " " << low << " " << high << " " << converter.getPhysDensity(density) << " "
        << peak << " " << uzGas << " " << uzLiquid << " " << uzGas - uzLiquid << " " << inside[2] << " "
        << converter.getPhysForce(force[2]) << std::endl;

  return gas > 0. && inside[3] > 0. && density > 0. && std::isfinite(density) && std::isfinite(inside[2]) &&
         std::isfinite(uzGas) && std::isfinite(uzLiquid) && std::isfinite(force[2]) && std::isfinite(peak) &&
         converter.getLatticeVelocity(peak) < 0.1;
}

bool getResults(MyCase& myCase, std::size_t iT)
{
  using T            = MyCase::value_t;
  using NSDESCRIPTOR = MyCase::descriptor_t_of<NavierStokes>;
  using PFDESCRIPTOR = MyCase::descriptor_t_of<Component1>;

  OstreamManager clout(std::cout, "getResults");
  auto&          sLatticeNS = myCase.getLattice(NavierStokes {});
  auto&          sLatticePF = myCase.getLattice(Component1 {});
  auto&          geometry   = myCase.getGeometry();
  const auto&    converter  = sLatticeNS.getUnitConverter();

  SuperLatticeDensity3D phi(sLatticePF);
  SuperSum3D<T>         sumPhi(phi, geometry, 1);
  SuperMin3D<T>         minPhi(phi, geometry, 1);
  SuperMax3D<T>         maxPhi(phi, geometry, 1);

  // Sample a fixed central region as well as the lightest cell. The core
  // extends to one quarter of the nominal radius on the study grids.
  auto&                params   = myCase.getParameters();
  const T              diameter = params.get<parameters::PHYS_CHAR_LENGTH>();
  const T              dx       = converter.getPhysDeltaX();
  const T              centre   = (params.get<parameters::DOMAIN_L>() * diameter - dx) / 2.;
  const auto           nodes    = params.get<parameters::DOMAIN_EXTENT>();
  IndicatorSphere3D<T> sphere({centre, centre, centre}, util::max(diameter / 8., dx));
  // In the periodic slab sample the bulk air from y = 0 through Ly/16.
  IndicatorCuboid3D<T> band({nodes[0] * dx, nodes[1] * dx / 16., nodes[2] * dx}, {0., 0., 0.});
  IndicatorF3D<T>&     core = params.get<parameters::FLAT_INTERFACE>() ? static_cast<IndicatorF3D<T>&>(band)
                                                                       : static_cast<IndicatorF3D<T>&>(sphere);
  SuperIndicatorFfromIndicatorF3D<T> coreCells(core, geometry);

  if (params.get<parameters::USE_ALLEN_CAHN>()) {
    // Diagnostic only. Liang computes the capillary force within its coupling.
    sLatticePF.executePostProcessors(stage::ChemPotCalc());
  }
  SuperLatticeExternalScalarField3D<T, PFDESCRIPTOR, CHEM_POTENTIAL> mu(sLatticePF);
  // SuperMax starts with a small positive value. Use the minimum of -mu for signed data.
  SuperConst3D<T, T>    minusOne(geometry, -1.);
  SuperIdentity3D<T, T> negativeMu(minusOne * mu);
  SuperMin3D<T>         minMu(mu, geometry, 1);
  SuperMin3D<T>         minNegativeMu(negativeMu, geometry, 1);

  int input[4] {};
  T   energy[2] {}, muLow {}, negativeMuLow {};
  minMu(&muLow, input);
  minNegativeMu(&negativeMuLow, input);
  const T pressureScale = converter.getConversionFactorPressure();
  T       sum[2] {}, totalSpeed[2] {}, coreRho[2] {};
  T       low {}, high {}, lowestRho {}, peak {}, liquidPeak {};
  sumPhi(sum, input);
  minPhi(&low, input);
  maxPhi(&high, input);

  if (params.get<parameters::PHASE_ONLY>()) {
    SuperLatticePhysVelocity3D                                 velocity(sLatticePF, sLatticePF.getUnitConverter());
    SuperEuklidNorm3D<T>                                       speed(velocity);
    SuperSum3D<T>                                              sumSpeed(speed, geometry, 1);
    SuperLatticeExternalScalarField3D<T, PFDESCRIPTOR, SOURCE> source(sLatticePF);
    SuperEuklidNorm3D<T>                                       absSource(source);
    SuperSum3D<T>                                              sumSource(absSource, geometry, 1);
    T                                                          totalSource[2] {};
    sumSpeed(totalSpeed, input);
    sumSource(totalSource, input);
    if (totalSpeed[0] != 0. || totalSource[0] != 0. || totalSpeed[1] != sum[1] || totalSource[1] != sum[1]) {
      clout << "Phase-only velocity or source check failed at step " << iT << std::endl;
      return false;
    }
    // Both peak speeds and kinetic energy vanish when every speed is zero.
    // RHO on the idle flow lattice is stale. Apply the coupling's affine
    // mixture rule directly to the phase extrema and the core average.
    SuperAverage3D<T> meanCorePhi(phi, coreCells);
    meanCorePhi(coreRho, input);
    StaticParametersD<T, PFDESCRIPTOR, MixtureRules::RHOS> mixture;
    mixture.set<MixtureRules::RHOS>({params.get<parameters::RHO_VAPOR>() / params.get<parameters::RHO_LIQUID>(), 1.});
    lowestRho  = util::min(MixtureRules().computeRho(low, mixture), MixtureRules().computeRho(high, mixture));
    coreRho[0] = MixtureRules().computeRho(coreRho[0], mixture);
  }
  else {
    SuperLatticeExternalScalarField3D<T, NSDESCRIPTOR, RHO>     rho(sLatticeNS);
    SuperMin3D<T>                                               minRho(rho, geometry, 1);
    SuperAverage3D<T>                                           meanCoreRho(rho, coreCells);
    SuperLatticePhysVelocity3D                                  velocity(sLatticeNS, converter);
    SuperEuklidNorm3D<T>                                        speed(velocity);
    SuperMax3D<T>                                               maxSpeed(speed, geometry, 1);
    SuperSum3D<T>                                               sumSpeed(speed, geometry, 1);
    SuperIndicatorFieldThreshold3D<T, PFDESCRIPTOR, PHIWETTING> liquid(geometry, sLatticePF, {1}, 0.99, "higher");
    SuperMax3D<T>                                               maxLiquidSpeed(speed, liquid);
    SuperLatticeKineticEnergy3D<T, NSDESCRIPTOR>                kinetic(sLatticeNS);
    SuperIdentity3D<T, T>                                       energyDensity(rho * kinetic);
    SuperSum3D<T>                                               sumEnergy(energyDensity, geometry, 1);
    sumEnergy(energy, input);
    sumSpeed(totalSpeed, input);
    minRho(&lowestRho, input);
    meanCoreRho(coreRho, input);
    maxSpeed(&peak, input);
    maxLiquidSpeed(&liquidPeak, input);
  }

  if (params.get<parameters::USE_ALLEN_CAHN>()) {
    OstreamManager                                              interface(std::cout, "interface");
    SuperIndicatorFieldThreshold3D<T, PFDESCRIPTOR, PHIWETTING> gasRegion(geometry, sLatticePF, {1}, 0.5, "lower");
    SuperSum3D<T>                                               gasSum(phi, gasRegion);
    T                                                           gasPhase[2] {};
    gasSum(gasPhase, input);
    interface << std::setprecision(12) << iT << " " << gasPhase[1];
    if (!params.get<parameters::PHASE_ONLY>()) {
      // Sample far water in a corner of the box or the middle of the slab.
      const T                            height = nodes[1] * dx;
      IndicatorCuboid3D<T>               middle({nodes[0] * dx, height / 16., nodes[2] * dx}, {0., height / 2., 0.});
      IndicatorCuboid3D<T>               corner({diameter / 8., diameter / 8., diameter / 8.}, {0., 0., 0.});
      SuperIndicatorFfromIndicatorF3D<T> waterCells(params.get<parameters::FLAT_INTERFACE>() ? middle : corner,
                                                    geometry);
      SuperLatticePhysIncPressure3D      pressure(sLatticeNS, converter);
      SuperAverage3D<T>                  inside(pressure, coreCells);
      SuperAverage3D<T>                  outside(pressure, waterCells);
      T                                  gasPressure[2] {}, waterPressure[2] {};
      inside(gasPressure, input);
      outside(waterPressure, input);
      interface << " " << gasPressure[0] - waterPressure[0];
    }
    interface << std::endl;
  }

  // The second component of SuperSum3D is the number of included cells.
  const T gas = sum[1] - sum[0];
  clout << std::setprecision(12) << iT << " " << converter.getPhysTime(iT) << " " << sum[1] << " " << gas << " " << low
        << " " << high << " " << converter.getPhysDensity(lowestRho) << " " << peak << " " << liquidPeak << " "
        << converter.getPhysDensity(coreRho[0]) << " " << coreRho[1] << " " << muLow * pressureScale << " "
        << -negativeMuLow * pressureScale << " " << energy[0] * pressureScale * dx * dx * dx << std::endl;
  return std::isfinite(gas) && std::isfinite(totalSpeed[0]) && std::isfinite(lowestRho) && lowestRho > 0. &&
         std::isfinite(muLow) && std::isfinite(negativeMuLow) && std::isfinite(energy[0]) &&
         std::isfinite(liquidPeak) && converter.getLatticeVelocity(peak) < 0.1;
}

bool simulate(MyCase& myCase)
{
  using T = MyCase::value_t;

  OstreamManager clout(std::cout, "simulate");
  auto&          sLatticeNS = myCase.getLattice(NavierStokes {});
  auto&          sLatticePF = myCase.getLattice(Component1 {});
  const auto&    converter  = sLatticeNS.getUnitConverter();
  auto&          params     = myCase.getParameters();

  const std::size_t iTmax     = converter.getLatticeTime(params.get<parameters::MAX_PHYS_T>());
  const std::size_t statIter  = params.get<parameters::LATTICE_STAT_ITER_T>();
  const bool        flat      = params.get<parameters::FLAT_INTERFACE>();
  const bool        phaseOnly = params.get<parameters::PHASE_ONLY>();
  const bool        vtk       = params.get<parameters::VTK_ENABLED>();
  const std::size_t vtkIter   = params.get<parameters::LATTICE_VTK_ITER_T>();

  // Omit overlap cells so each physical location appears exactly once.
  SuperVTMwriter3D<T>        vtmWriter("phaseFieldBubble3d", 0);
  SuperLatticeDensity3D      phi(sLatticePF);
  SuperLatticePhysVelocity3D velocityNS(sLatticeNS, converter);
  SuperLatticePhysVelocity3D velocityPF(sLatticePF, sLatticePF.getUnitConverter());
  if (vtk) {
    phi.getName()        = "phi";
    velocityNS.getName() = "velocity_m_s";
    velocityPF.getName() = "velocity_m_s";
    vtmWriter.createMasterFile();
    vtmWriter.addFunctor(phi);
    if (phaseOnly) {
      vtmWriter.addFunctor(velocityPF);
    }
    else {
      vtmWriter.addFunctor(velocityNS);
    }
  }

  util::Timer<T> timer(iTmax, myCase.getGeometry().getStatistics().getNvoxel());
  timer.start();

  const T           g        = params.get<parameters::GRAVITY>()[2];
  const bool        rise     = g != 0.;
  const std::size_t start    = converter.getLatticeTime(params.get<parameters::PHYS_START_T>());
  auto&             buoyancy = myCase.setCouplingOperator("Buoyancy", PeriodicBuoyancy {}, NavierStokes {}, sLatticeNS,
                                                          Component1 {}, sLatticePF);
  if (rise) {
    // The phase integral is conserved in a periodic domain. Compute the
    // pressure gradient once from the actual initialized density field.
    SuperLatticeExternalScalarField3D<T, MyCase::descriptor_t, RHO> rho(sLatticeNS);
    SuperAverage3D<T>                                               average(rho, myCase.getGeometry(), 1);
    int                                                             input[4] {};
    T                                                               mean[2] {};
    average(mean, input);
    buoyancy.setParameter<MixtureRules::RHOS>(
        {params.get<parameters::RHO_VAPOR>() / params.get<parameters::RHO_LIQUID>(), 1.});
    buoyancy.setParameter<PeriodicBuoyancy::MEAN_RHO>(mean[0]);
    clout << std::setprecision(12) << "Mean density (kg/m3) = " << converter.getPhysDensity(mean[0]) << std::endl;
    clout << "step time_s gravity_z_m_s2 cells gas_cells gas_voxels min_phi max_phi min_density_kg_m3 max_speed_m_s"
          << " gas_z_m_s water_z_m_s slip_z_m_s inside_z_m_s net_body_force_N" << std::endl;
  }
  else {
    clout << "step time_s cells gas_cells min_phi max_phi min_density_kg_m3 max_speed_m_s max_liquid_speed_m_s"
          << " mean_core_density_kg_m3 core_cells min_mu_Pa max_mu_Pa kinetic_energy_J" << std::endl;
  }

  auto update = [&](std::size_t iT) {
    updatePhaseField(myCase);
    T acceleration = g;
    if (rise) {
      if (iT < start) {
        PolynomialStartScale<T, std::size_t>(start, g)(&acceleration, &iT);
      }
      if (iT <= start) {
        buoyancy.setParameter<parameters::GRAVITY>(
            {0., 0., converter.getLatticeVelocity(acceleration * converter.getPhysDeltaT())});
      }
      buoyancy.apply();
    }
    applyPhaseCoupling(myCase);
    return acceleration;
  };
  const T initialGravity = update(0);
  if (!(rise ? getRiseResults(myCase, 0, initialGravity) : getResults(myCase, 0))) {
    return false;
  }

  for (std::size_t iT = 1; iT <= iTmax; ++iT) {
    if (!phaseOnly) {
      sLatticeNS.collideAndStream();
    }
    sLatticePF.collideAndStream();
    const T acceleration = update(iT);

    const bool finite = std::isfinite(phaseOnly ? sLatticePF.getStatistics().getAverageEnergy()
                                                : sLatticeNS.getStatistics().getAverageEnergy());
    if (iT % statIter == 0 || iT == iTmax || (flat && (iT & (iT - 1)) == 0) || !finite) {
      if (!(rise ? getRiseResults(myCase, iT, acceleration) : getResults(myCase, iT)) || !finite) {
        clout << "Density, finiteness or lattice speed check failed at step " << iT << std::endl;
        return false;
      }
    }
    if (vtk && vtkIter > 0 && iT % vtkIter == 0 && iT < iTmax) {
      vtmWriter.write(iT);
    }
  }

  timer.stop();
  timer.printSummary();
  if (vtk) {
    vtmWriter.write(iTmax);
  }
  return true;
}

int main(int argc, char* argv[])
{
  initialize(&argc, &argv);

  MyCase::ParametersD myCaseParameters;
  {
    using namespace olb::parameters;
    myCaseParameters.set<RESOLUTION>(24);
    myCaseParameters.set<GRAVITY>({0., 0., 0.});
    myCaseParameters.set<PHYS_START_T>(0.);
    myCaseParameters.set<USE_INTERFACE_TRT>(true);
    myCaseParameters.set<USE_RLB>(false);
    myCaseParameters.set<MATCH_INITIAL_VOLUME>(false);
    myCaseParameters.set<INITIALIZE_CAPILLARY_PRESSURE>(false);
    myCaseParameters.set<FLAT_INTERFACE>(false);
    myCaseParameters.set<PHASE_ONLY>(false);
    myCaseParameters.set<USE_ALLEN_CAHN>(false);
    myCaseParameters.set<USE_LIANG_SINGLE>(false);
    myCaseParameters.set<VTK_ENABLED>(false);
    myCaseParameters.set<LATTICE_VTK_ITER_T>(0);
    myCaseParameters.set<PHASE_RELAXATION_STEPS>(0);
    myCaseParameters.set<DOMAIN_EXTENT>({4., 128., 4.}); // slab grid in cells
    myCaseParameters.set<INTERFACE_SHIFT>(0.);           // slab offset in cells
    myCaseParameters.set<collision::ITRT::TAU_MINUS>(1.);
    myCaseParameters.set<OVERLAP>(2);
    myCaseParameters.set<DOMAIN_L>(3.); // periodic box side in bubble diameters
    myCaseParameters.set<PHYS_CHAR_LENGTH>(1.66811966979271e-3);
    myCaseParameters.set<LATTICE_RELAXATION_TIME>(0.50075);
    myCaseParameters.set<RHO_LIQUID>(993.3);
    myCaseParameters.set<RHO_VAPOR>(1.138);
    myCaseParameters.set<NU_LIQUID>(6.96e-7);
    myCaseParameters.set<NU_VAPOR>(1.90e-5 / 1.138);
    myCaseParameters.set<SURFACE_TENSION>(0.07005);
    myCaseParameters.set<parameters::INTERFACE_WIDTH>(6.);
    myCaseParameters.set<RELAXATION_TIME_PF>(0.8);
    myCaseParameters.set<descriptors::ADDEND>(0.);
    myCaseParameters.set<MAX_PHYS_T>(0.001);
    myCaseParameters.set<LATTICE_STAT_ITER_T>(24);
  }
  myCaseParameters.fromCLI(argc, argv);
  const auto gravity = myCaseParameters.get<parameters::GRAVITY>();
  if (gravity[0] != 0. || gravity[1] != 0. || !std::isfinite(gravity[2]) ||
      myCaseParameters.get<parameters::PHYS_START_T>() < 0. ||
      (gravity[2] != 0. &&
       (!myCaseParameters.get<parameters::USE_ALLEN_CAHN>() || myCaseParameters.get<parameters::PHASE_ONLY>() ||
        myCaseParameters.get<parameters::FLAT_INTERFACE>()))) {
    throw std::invalid_argument("Vertical gravity requires a coupled Allen-Cahn sphere and a nonnegative start time");
  }
  if (myCaseParameters.get<parameters::USE_LIANG_SINGLE>() &&
      (!myCaseParameters.get<parameters::USE_ALLEN_CAHN>() || !myCaseParameters.get<parameters::PHASE_ONLY>())) {
    throw std::invalid_argument("LiangSingle requires a motionless Allen-Cahn case");
  }
  if (myCaseParameters.get<parameters::USE_ALLEN_CAHN>() &&
      (myCaseParameters.get<parameters::PHASE_RELAXATION_STEPS>() > 0 ||
       myCaseParameters.get<descriptors::ADDEND>() != 0.)) {
    throw std::invalid_argument("The penalty and preliminary relaxation apply only to Cahn-Hilliard");
  }
  if (myCaseParameters.get<parameters::PHASE_RELAXATION_STEPS>() > 0 &&
      (myCaseParameters.get<parameters::PHASE_ONLY>() || !myCaseParameters.get<parameters::FLAT_INTERFACE>() ||
       myCaseParameters.get<parameters::INITIALIZE_CAPILLARY_PRESSURE>())) {
    throw std::invalid_argument("Phase relaxation requires a coupled flat slab with uniform starting pressure");
  }
  if (myCaseParameters.get<parameters::FLAT_INTERFACE>()) {
    const auto nodes = myCaseParameters.get<parameters::DOMAIN_EXTENT>();
    for (unsigned i = 0; i < MyCase::d; ++i) {
      if (nodes[i] < 2. || nodes[i] != std::floor(nodes[i])) {
        throw std::invalid_argument("Specify integer slab dimensions of at least two cells");
      }
    }
    if (myCaseParameters.get<parameters::MATCH_INITIAL_VOLUME>() ||
        nodes[1] < 4. * myCaseParameters.get<parameters::INTERFACE_WIDTH>() ||
        std::abs(myCaseParameters.get<parameters::INTERFACE_SHIFT>()) > .5) {
      throw std::invalid_argument("Use a separated slab with no spherical volume match and at most half a cell shift");
    }
  }
  if (myCaseParameters.get<parameters::USE_RLB>() && myCaseParameters.get<parameters::USE_INTERFACE_TRT>()) {
    throw std::invalid_argument("Select either regularized or interface TRT dynamics");
  }
  if (myCaseParameters.get<parameters::RESOLUTION>() < 1 || myCaseParameters.get<parameters::OVERLAP>() < 1 ||
      myCaseParameters.get<parameters::LATTICE_STAT_ITER_T>() < 1 ||
      myCaseParameters.get<parameters::LATTICE_VTK_ITER_T>() < 0 ||
      myCaseParameters.get<parameters::PHYS_CHAR_LENGTH>() <= 0. ||
      myCaseParameters.get<parameters::RHO_LIQUID>() <= 0. || myCaseParameters.get<parameters::RHO_VAPOR>() <= 0. ||
      myCaseParameters.get<parameters::NU_LIQUID>() <= 0. || myCaseParameters.get<parameters::NU_VAPOR>() <= 0. ||
      myCaseParameters.get<parameters::SURFACE_TENSION>() < 0. ||
      myCaseParameters.get<parameters::RELAXATION_TIME_PF>() <= 0.5 ||
      myCaseParameters.get<collision::ITRT::TAU_MINUS>() <= 0.5 ||
      myCaseParameters.get<parameters::INTERFACE_WIDTH>() <= 0. ||
      myCaseParameters.get<parameters::LATTICE_RELAXATION_TIME>() <= 0.5 ||
      myCaseParameters.get<parameters::DOMAIN_L>() <= 1. || myCaseParameters.get<parameters::MAX_PHYS_T>() <= 0.) {
    throw std::invalid_argument("Invalid bubble properties, discretization or output interval");
  }

  Mesh   mesh = createMesh(myCaseParameters);
  MyCase myCase(myCaseParameters, mesh);
  prepareGeometry(myCase);
  prepareLattice(myCase);
  setInitialValues(myCase);
  return simulate(myCase) ? 0 : 1;
}
