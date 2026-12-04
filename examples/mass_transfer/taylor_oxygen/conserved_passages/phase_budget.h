// SPDX-License-Identifier: GPL-2.0-or-later
#pragma once
#include <olb.h>
#include <array>
#include <fstream>
#include <iomanip>
#include <limits>
#include <string>
#include <vector>

namespace phase_budget {
using namespace olb;
inline std::string mode = "original";
inline int auditEvery = 0;
inline int stepScale = 1;
inline int passages = 0;

// The axial direction is periodic. The four physical planes of the duct have
// known coordinates; the stock wall operator takes this distance divided by
// the length of its discrete link.
class StraightDuct final : public IndicatorCuboid3D<double> {
  int n;
public:
  explicit StraightDuct(int width)
    : IndicatorCuboid3D<double>({double(4*width+6),double(width),double(width)}, {-3.,.5,.5}), n(width) {}
  bool distance(double& result, const Vector<double,3>& origin,
                const Vector<double,3>& direction, int) override {
    double intersection=std::numeric_limits<double>::infinity();
    for (int d : {1,2}) {
      if (direction[d]==0.) continue;
      const double wall=direction[d]>0. ? n+.5 : .5;
      const double along=(wall-origin[d])/direction[d];
      if (along>=0.) intersection=std::min(intersection,along);
    }
    if (!std::isfinite(intersection)) return false;
    result=intersection*norm(direction);
    return true;
  }
};

class PassageClock {
  double last=0., unwrapped=0., previousTime=-1., startPosition=0.;
  int beyond=0;
public:
  bool complete(int step,int n,double centre,bool observed) {
    if (passages==0) return false;
    const double t=step*(.36*stepScale)/(n*n);
    const double oldPosition=unwrapped;
    unwrapped=previousTime<0 ? centre : unwrapped+std::remainder(centre-last,4.*n);
    if (previousTime>=0. && previousTime<1.875 && t>=1.875)
      startPosition=oldPosition+(unwrapped-oldPosition)*(1.875-previousTime)/(t-previousTime);
    previousTime=t;
    last=centre;
    if (t>1.875 && unwrapped-startPosition>=4.*n*passages && observed) ++beyond;
    return beyond>=2;
  }
};

template<class D>
int linkType(int x, int y, int z, int i, int n) {
  const auto c = descriptors::c<D>(i);
  const bool wrap = x+c[0]<0 || x+c[0]>=4*n;
  const int walls = int(y+c[1]<1 || y+c[1]>n) + int(z+c[2]<1 || z+c[2]>n);
  return walls ? (wrap ? 4 : 1+walls) : int(wrap);
}

template<class D, class LATTICE>
void wallLinks(LATTICE& lattice, int n, const std::string& name, bool exact) {
  auto& block = lattice.getBlock(0);
  std::ofstream out(name + "_links.csv");
  out << std::setprecision(17) << "class,count,missing,extra,off_half,q_min,q_max\n";
  std::array<long,5> count{}, missing{}, extra{}, offHalf{};
  std::array<double,5> low, high;
  low.fill(10.); high.fill(-10.);
  for (int x=0; x<4*n; ++x) for (int y=1; y<=n; ++y) for (int z=1; z<=n; ++z) {
    auto cell = block.get(x,y,z);
    for (int i=1; i<D::q; ++i) {
      const int kind = linkType<D>(x,y,z,i,n);
      const bool wall = kind>=2;
      const double q = cell.template getFieldComponent<descriptors::BOUZIDI_DISTANCE>(i);
      ++count[kind];
      missing[kind] += wall && q<0.;
      extra[kind] += !wall && q>=0.;
      offHalf[kind] += wall && q>=0. && std::abs(q-.5)>1e-12;
      low[kind]=std::min(low[kind],q);
      high[kind]=std::max(high[kind],q);
      if (exact && (wall ? q!=.5 : q>=0.))
        throw std::runtime_error("Unexpected link on the analytic square duct");
    }
  }
  for (int k=0; k<5; ++k) out << k << ',' << count[k] << ',' << missing[k] << ',' << extra[k] << ','
      << offHalf[k] << ',' << low[k] << ',' << high[k] << '\n';
}

// A population leaving a fluid cell must enter its periodic neighbour, or
// return to its opposite direction on that same cell after hitting a flat wall.
template<class D, class BLOCK>
class Ledger {
  int n;
  BLOCK& block;
  std::vector<double> sent;
  std::ofstream out;
  std::size_t offset(int x,int y,int z) const {
    return ((std::size_t(x)*n+y-1)*n+z-1)*D::q;
  }
public:
  Ledger(BLOCK& b,int width) : n(width),block(b) {
    if (!auditEvery) return;
    sent.resize(std::size_t(4)*n*n*n*D::q);
    out.open("phase_budget.csv");
    out << std::setprecision(17) << "step,gas_before,gas_after_collision,gas_after_stream,gas_after_coupling";
    for (auto s: {"bulk","periodic","face","corner","periodic_wall"}) out << ",delta_" << s << ",abs_" << s;
    out << '\n';
  }
  long double gas() {
    long double sum=0.;
    for (int x=0; x<4*n; ++x) for (int y=1; y<=n; ++y) for (int z=1; z<=n; ++z)
      sum += 1.-block.get(x,y,z).computeRho();
    return sum;
  }
  void capture() {
    for (int x=0; x<4*n; ++x) for (int y=1; y<=n; ++y) for (int z=1; z<=n; ++z) {
      auto cell=block.get(x,y,z);
      for (int i=0; i<D::q; ++i) sent[offset(x,y,z)+i]=cell[i];
    }
  }
  template<class LATTICE,class COUPLE>
  void advance(LATTICE& lattice, COUPLE& couple, int step) {
    const auto before=gas();
    lattice.collide();
    const auto collided=gas();
    capture();
    lattice.AndStream();
    const auto streamed=gas();
    std::array<long double,5> change{}, absolute{};
    for (int x=0; x<4*n; ++x) for (int y=1; y<=n; ++y) for (int z=1; z<=n; ++z) {
      for (int i=0; i<D::q; ++i) {
        const int kind=linkType<D>(x,y,z,i,n);
        const auto c=descriptors::c<D>(i);
        const double expected=sent[offset(x,y,z)+i];
        const double received=kind>=2 ? block.get(x,y,z)[descriptors::opposite<D>(i)] :
            block.get((x+c[0]+4*n)%(4*n),y+c[1],z+c[2])[i];
        const double mass=expected-received;
        change[kind]+=mass;
        absolute[kind]+=std::abs(mass);
      }
    }
    couple();
    out << step << ',' << before << ',' << collided << ',' << streamed << ',' << gas();
    for (int i=0; i<5; ++i) out << ',' << change[i] << ',' << absolute[i];
    out << '\n';
    out.flush();
  }
};
} // namespace phase_budget
