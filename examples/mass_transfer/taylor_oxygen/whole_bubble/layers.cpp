// Conservative diffusion normal to a moving material patch, in liquid volume per initial area.
#include <algorithm>
#include <cmath>
#include <vector>

extern "C" int advance_layers(int nt, int nf, int nr, const double* time, const double* area,
    const double* curvature, const double* gaussian, const double* wall, double diffusivity,
    double depth, double max_step, double* mass, double* diagnostics) {
  double max_balance = 0., outer_c = 0., min_c = 1., max_c = 0., min_extent = 1., max_extent = 0.;
  for (int face = 0; face < nf; ++face) {
    const double area0 = area[face];
    double qmax = depth;
    for (int t = 0; t < nt; ++t) {
      const int i = t*nf+face;
      const double stretch = area[i]/area0, k = curvature[i], g = gaussian[i];
      const double principal = .5*(k-std::sqrt(std::max(0., k*k-4*g)));
      double limit = std::min(wall[i], 3*depth/stretch);
      if (principal < 0.) limit = std::min(limit, -.6/principal);
      qmax = std::min(qmax, stretch*limit*(1+limit*(.5*k+limit*g/3)));
    }
    if (!(qmax > 0) || !std::isfinite(qmax)) return 1;
    const double dq = qmax/nr;
    std::vector<double> c(nr, 0.), left(nr+1), right(nr+1), high(nr), rhs(nr);
    auto metric = [&](int t, std::vector<double>& weights) {
      const int i = t*nf+face;
      const double stretch = area[i]/area0, k = curvature[i], g = gaussian[i];
      double n = 0.;
      for (int j = 0; j <= nr; ++j) {
        const double q = j*dq/stretch;
        if (j) n += dq/(stretch*(1+n*(k+n*g)));
        for (int z = 0; z < 3; ++z) n -= (n*(1+n*(.5*k+n*g/3))-q)/(1+n*(k+n*g));
        const double jac = stretch*(1+n*(k+n*g));
        if (!(jac > 0.) || std::abs(n*(1+n*(.5*k+n*g/3))-q) > 1e-15) return false;
        weights[j] = diffusivity*jac*jac;
      }
      min_extent = std::min(min_extent, n);
      max_extent = std::max(max_extent, n);
      return n <= wall[i]+1e-12;
    };
    double supply = 0.;
    if (!metric(0, left)) return 2;
    mass[face] = 0.;
    for (int t = 1; t < nt; ++t) {
      if (!metric(t, right)) return 2;
      const double interval = time[t]-time[t-1];
      const int count = std::max(1, int(std::ceil(interval/max_step-1e-10)));
      const double dt = interval/count, scale = dt/(dq*dq);
      for (int s = 1; s <= count; ++s) {
        const double f = double(s)/count;
        double below = 2*scale*(left[0]+f*(right[0]-left[0]));
        const double surface_weight = below;
        for (int j = 0; j < nr; ++j) {
          const double above = j+1 == nr ? 0. : scale*(left[j+1]+f*(right[j+1]-left[j+1]));
          const double pivot = 1+below+above-(j ? below*high[j-1] : 0.);
          high[j] = above/pivot;
          rhs[j] = (c[j]+below*(j ? rhs[j-1] : 1.))/pivot;
          below = above;
        }
        c[nr-1] = rhs[nr-1];
        for (int j = nr-2; j >= 0; --j) c[j] = rhs[j]+high[j]*c[j+1];
        supply += dq*surface_weight*(1-c[0]);
        outer_c = std::max(outer_c, c.back());
        min_c = std::min(min_c, c.back());
        max_c = std::max(max_c, c.front());
      }
      double inventory = 0.;
      for (double v : c) {
        if (!std::isfinite(v) || v < -1e-13 || v > 1+1e-13) return 3;
        inventory += v*dq;
      }
      max_balance = std::max(max_balance, std::abs(inventory-supply)/std::max(supply, 1e-30));
      mass[t*nf+face] = supply*area0;
      std::swap(left, right);
    }
  }
  diagnostics[0] = max_balance; diagnostics[1] = outer_c;
  diagnostics[2] = min_c; diagnostics[3] = max_c;
  diagnostics[4] = min_extent; diagnostics[5] = max_extent;
  return 0;
}
