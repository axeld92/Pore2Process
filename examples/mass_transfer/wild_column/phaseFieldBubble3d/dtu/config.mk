# OpenLB 1.9r0, GCC with OpenMP. Build inside the single-node allocation.
CXX             := g++
CC              := gcc
CXXFLAGS        := -O3 -march=native -Wall -std=c++20
PARALLEL_MODE   := OMP
OMPFLAGS        := -fopenmp
PLATFORMS       := CPU_SISD
FLOATING_POINT_TYPE := double
FEATURES        :=
USE_EMBEDDED_DEPENDENCIES := ON
