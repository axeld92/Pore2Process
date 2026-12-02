// SPDX-License-Identifier: GPL-2.0-or-later
#include "oxygen.h"
#include "carrier.h"
#include <iostream>

int main(int argc, char* argv[]) {
  olb::initialize(&argc,&argv);
  try {
    if (argc!=7) throw std::invalid_argument("Expected a mode and five case parameters");
    const std::string mode = argv[1];
    const int n = std::stoi(argv[2]), steps = std::stoi(argv[4]), every = std::stoi(argv[5]);
    const double d = std::stod(argv[3]), initial = std::stod(argv[6]);
    if (mode=="hydro") {
      if (n<8 || n>128 || steps<1 || every<1 || !(d>0. && d<=4.) || !(initial>=2. && initial<=8.))
        throw std::invalid_argument("hydro N drive steps interval interface_width");
      carrier::run({n,steps,every,d,initial});
      return 0;
    }
    if ((mode!="film" && mode!="bubble" && mode!="projected") || n<4 || n>512 || steps<1 || every<1 ||
        !(d>0. && d<=1.) || !(initial>=0. && initial<=1.))
      throw std::invalid_argument("Invalid oxygen case parameters");
    oxygen::run(oxygen::Domain(n,mode=="film"),d,steps,every,initial,mode=="projected");
  } catch (const std::exception& e) {
    std::cerr << e.what() << std::endl;
    return 1;
  }
}
