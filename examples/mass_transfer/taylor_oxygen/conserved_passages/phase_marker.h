// SPDX-License-Identifier: GPL-2.0-or-later
#pragma once
#include <olb.h>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <numbers>

namespace phase_marker {
inline bool gas=false;
inline bool explicitAngle=false;
inline bool stockAngle=false;
inline bool fixedLiquid=false;
inline double liquid(double marker) { return gas ? 1.-marker : marker; }
inline double gasFraction(double marker) { return gas ? marker : 1.-marker; }
inline double angle() { return (gas ? 2. : 1.)*std::numbers::pi/3.; }

// Rotating n about any tangent gives (R n / |n|) . n = |n| cos(theta).
// The tanh addition identity evaluates precisely the stock 3D wall profile
// on a planar face even when the tangential gradient vanishes at rest.
template<class BLOCK>
void setPlanarStatistics(BLOCK& block,int n,double width) {
  if ((!explicitAngle && !fixedLiquid) || stockAngle) return;
  const double face=std::exp(4.*std::cos(angle())/width);
  const double corner=std::exp(4.*std::sqrt(2.)*std::cos(angle())/width);
  auto set=[&](int x,int y,int z,int fy,int fz,double factor) {
    const double p=block.get(x,fy,fz).template getFieldComponent<olb::descriptors::STATISTIC>(0);
    auto wall=block.get(x,y,z);
    auto statistic=wall.template getField<olb::descriptors::STATISTIC>();
    statistic[0]=fixedLiquid ? 0. : p>=.995 ? 1. : p<=.005 ? 0. : factor*p/(1.-p+factor*p);
    wall.template setField<olb::descriptors::STATISTIC>(statistic);
  };
  for (int x=0;x<4*n;++x) {
    for (int s=1;s<=n;++s) {
      set(x,0,s,1,s,face); set(x,n+1,s,n,s,face);
      set(x,s,0,s,1,face); set(x,s,n+1,s,n,face);
    }
    for (int y:{0,n+1}) for (int z:{0,n+1})
      set(x,y,z,std::clamp(y,1,n),std::clamp(z,1,n),corner);
  }
}

// On a planar face the three-dimensional wetting operator shifts the
// inverse tanh profile by cos(theta). Read the solid statistic actually sent
// to the phase–momentum coupling and compare it with both possible rules.
template<class BLOCK>
void wallProbe(BLOCK& block,int n,int step,double width) {
  std::ofstream out("wetting.csv",step==0 ? std::ios::trunc : std::ios::app);
  if (step==0) out<<"step,transition_sites,exactly_one,nonfinite_ghosts,mean_ghost,max_fixed_one_error,max_angle_error,cell_theta_min,cell_theta_max\n";
  long count=0,ones=0,nonfinite=0;
  double sum=0.,fixed=0.,prescribed=0.,lo=10.,hi=-10.;
  for (int x=0;x<4*n;++x) for (int s=2;s<n;++s) for (int d:{1,2}) for (int side:{0,1}) {
    olb::Vector<int,3> wall{x,s,s};
    wall[d]=side ? n+1 : 0;
    auto fluid=wall;
    fluid[d]=side ? n : 1;
    auto solid=block.get(wall);
    const double p=block.get(fluid).template getFieldComponent<olb::descriptors::STATISTIC>(0);
    if (!std::isfinite(p) || p<=.005 || p>=.995) continue;
    const double value=solid.template getFieldComponent<olb::descriptors::STATISTIC>(0);
    const double local=solid.template getField<olb::descriptors::THETA>();
    const double expected=.5*(1.+std::tanh(std::atanh(2*p-1.)+2*std::cos(angle())/width));
    ++count;
    lo=std::min(lo,local);hi=std::max(hi,local);
    if (!std::isfinite(value)) {++nonfinite;continue;}
    ones+=value==1.;sum+=value;
    fixed=std::max(fixed,std::abs(1.-value));
    prescribed=std::max(prescribed,std::abs(expected-value));
  }
  out<<std::setprecision(17)<<step<<','<<count<<','<<ones<<','<<nonfinite<<','
     <<(count>nonfinite ? sum/(count-nonfinite) : 0.)<<','<<fixed<<','
     <<prescribed<<','<<lo<<','<<hi<<'\n';
}
} // namespace phase_marker
