// SPDX-License-Identifier: GPL-2.0-or-later
#pragma once
#include <olb.h>
#include <fstream>
#include <vector>

namespace oxygen {
// Conservative transfer on the projected liquid faces of the frozen bubble.
// Each face owns one flux; equal and opposite rest-population increments
// preserve both the face balance and the molecular boundary packets.
class FaceAdvection {
  struct Face { int donor, receiver, upstream; double volume; };
  std::vector<Face> faces;
  std::vector<double> value, increment;
  int substeps;

  static double minmod(double a, double b) {
    return a*b>0 ? std::copysign(std::min(std::abs(a),std::abs(b)),a) : 0.;
  }
public:
  template<typename Grid, typename Coords>
  FaceAdvection(const Grid& d, const Coords& liquid) : value(liquid.size()), increment(liquid.size()) {
    std::vector<int> ids(std::size_t(d.nx)*d.ny*d.nz,-1);
    const auto offset=[&](auto p) { return (p[0]*d.ny+p[1])*d.nz+p[2]; };
    for (int i=0; i<int(liquid.size()); ++i) ids[offset(liquid[i])]=i;
    std::ifstream input("faces.bin",std::ios::binary);
    std::vector<double> outgoing(liquid.size());
    for (int i=0; i<int(liquid.size()); ++i) {
      std::array<double,3> rate;
      if (!input.read(reinterpret_cast<char*>(rate.data()),sizeof(rate)))
        throw std::runtime_error("Incomplete projected-face field");
      for (int axis=0; axis<3; ++axis) {
        const double q=rate[axis];
        if (!std::isfinite(q)) throw std::runtime_error("Nonfinite face flow");
        if (q==0.) continue;
        olb::LatticeR<3> direction{0,0,0};
        direction[axis]=1;
        const int j=ids[offset(d.wrap(liquid[i]+direction))];
        if (j<0) throw std::runtime_error("Flux across a material boundary");
        const int donor=q>0 ? i : j, receiver=q>0 ? j : i;
        const auto upstream=d.wrap(q>0 ? liquid[i]-direction : liquid[j]+direction);
        faces.push_back({donor,receiver,ids[offset(upstream)],std::abs(q)});
        outgoing[donor]+=std::abs(q);
      }
    }
    if (input.peek()!=std::char_traits<char>::eof())
      throw std::runtime_error("Unexpected projected-face file size");
    const double maxCourant=*std::max_element(outgoing.begin(),outgoing.end());
    substeps=std::max(1,int(std::ceil(maxCourant/.4)));
    for (auto& face : faces) face.volume/=substeps;
  }
  template<typename BLOCK, typename COORDS>
  void apply(BLOCK& block, const COORDS& liquid) {
    for (std::size_t i=0; i<liquid.size(); ++i) value[i]=block.get(liquid[i]).computeRho();
    for (int sub=0;sub<substeps;++sub) {
      std::fill(increment.begin(),increment.end(),0.);
      for (const auto& f : faces) {
        const double c=value[f.donor];
        const double slope=f.upstream<0 ? 0. : minmod(c-value[f.upstream],value[f.receiver]-c);
        const double amount=f.volume*(c+.5*slope);
        increment[f.donor]-=amount;
        increment[f.receiver]+=amount;
      }
      for (std::size_t i=0; i<liquid.size(); ++i) {
        value[i]+=increment[i];
        block.get(liquid[i])[0]+=increment[i];
      }
    }
  }
};
} // namespace oxygen
