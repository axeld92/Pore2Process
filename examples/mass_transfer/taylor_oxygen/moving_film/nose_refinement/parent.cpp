// SPDX-License-Identifier: GPL-2.0-or-later
#include <olb.h>
#include <array>
#include <fstream>
#include <set>
#include <vector>

// Store the hydrodynamic and phase non-equilibrium populations using each
// lattice's own equilibrium. The patch uses these data only at startup and
// on its outer shell. Coordinates x may cross the parent periodic seam.
class ParentObserver {
  std::set<int> steps;
  std::array<int,6> bounds;
public:
  ParentObserver() {
    std::ifstream schedule("capture.txt");
    for (int& value : bounds) schedule >> value;
    int step;
    while (schedule >> step) steps.insert(step);
    if (!schedule.eof() || steps.empty()) throw std::runtime_error("Invalid parent capture schedule");
  }
  bool wants(int step) const { return steps.contains(step); }
  template<class NS, class AC>
  void capture(int step, int n, NS& ns, AC& phase) const {
    if (!wants(step)) return;
    std::ofstream out("parent_"+std::to_string(step)+".bin", std::ios::binary);
    std::vector<std::array<double,43>> slab((bounds[3]-bounds[2]+1)*(bounds[5]-bounds[4]+1));
    for (int x=bounds[0]; x<=bounds[1]; ++x) {
      int i=0;
      for (int y=bounds[2]; y<=bounds[3]; ++y) for (int z=bounds[4]; z<=bounds[5]; ++z) {
        auto c=ns.get((x+4*n)%(4*n),y,z);
        auto g=phase.get((x+4*n)%(4*n),y,z);
        auto& v=slab[i++];
        v[0]=g.computeRho();
        c.computeRhoU(v[1],v.data()+2);
        c.getDynamics()->computeEquilibrium(c,v[1],v.data()+2,v.data()+5);
        g.getDynamics()->computeEquilibrium(g,v[0],v.data()+2,v.data()+24);
        for (int k=0; k<19; ++k) {
          v[5+k]=c[k]-v[5+k];
          v[24+k]=g[k]-v[24+k];
        }
      }
      out.write(reinterpret_cast<const char*>(slab.data()),slab.size()*sizeof(slab[0]));
    }
    if (!out) throw std::runtime_error("Could not write parent states");
  }
};
#include "parent_carrier.h"

int main(int argc,char** argv) {
  olb::initialize(&argc,&argv);
  try {
    if (argc!=3) throw std::runtime_error("Expected parent grid size and final step");
    const int n=std::stoi(argv[1]), end=std::stoi(argv[2]);
    carrier::run({n,end,std::max(1,end/60),1.,4.});
  } catch (const std::exception& e) { std::cerr<<e.what()<<std::endl; return 1; }
}
