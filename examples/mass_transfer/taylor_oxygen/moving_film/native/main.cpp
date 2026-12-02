// SPDX-License-Identifier: GPL-2.0-or-later
#include "moving_observer.h"
#include "observed_carrier.h"

int main(int argc, char* argv[]) {
  olb::initialize(&argc,&argv);
  try {
    if (argc != 4) throw std::invalid_argument("Expected resolution, number of steps and history stride");
    carrier::Config grid{std::stoi(argv[1]),std::stoi(argv[2]),std::stoi(argv[3]),1.,4.};
    if (grid.n < 12 || grid.n > 160 || grid.n%2 || grid.steps<1 || grid.every<1)
      throw std::invalid_argument("Unsupported even carrier size, end step or history stride");
    carrier::run(grid);
  } catch (const std::exception& e) {
    std::cerr<< e.what() <<std::endl;
    return 1;
  }
}
