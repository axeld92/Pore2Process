// SPDX-License-Identifier: GPL-2.0-or-later
#pragma once
#include <olb.h>
#include <array>
#include <cstdio>
#include <fstream>
#include <set>
#include <string>

class MovingObserver {
  std::set<int> steps;
public:
  MovingObserver() {
    std::ifstream input("observe.txt");
    int step;
    while (input >> step) steps.insert(step);
    if (!input.eof()) throw std::runtime_error("Invalid observation schedule");
  }
  bool wants(int step) const { return steps.contains(step); }
  template<typename Block>
  void slice(int step, int n, Block& phase) const {
    if (!wants(step)) return;
    std::string name = "slice_" + std::to_string(step) + ".bin";
    std::string partial = name + ".partial";
    std::ofstream out(partial, std::ios::binary);
    for (int x=0; x<4*n; ++x) for (int y=1; y<=n; ++y) {
      for (int z=n/2-1; z<=n/2+2; ++z) {
        auto cell=phase.get(x,y,z);
        auto u=cell.template getField<olb::descriptors::VELOCITY>();
        std::array<double,4> row{cell.computeRho(),u[0],u[1],u[2]};
        out.write(reinterpret_cast<const char*>(row.data()), sizeof(row));
      }
    }
    out.close();
    if (!out || std::rename(partial.c_str(), name.c_str()))
      throw std::runtime_error("Could not complete centre-plane slice");
  }
};
