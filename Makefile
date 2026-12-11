CXX ?= g++
# -fno-math-errno lets sqrt() be inlined and vectorized (results are unchanged).
# -ffp-contract=off keeps the floating-point rounding of the original code (no fused multiply-adds).
# Do not use -ffast-math: the code relies on IEEE NaN checks.
CXXFLAGS = -std=c++17 -w -O3 -fno-math-errno -ffp-contract=off -Iinclude
ARCH     = -march=native
OPENMP   = -fopenmp

SOURCES = bprestr.cpp main.cpp tatom.cpp tbond.cpp tdihed.cpp textutils.cpp timpro.cpp tmolecule.cpp tposrestr.cpp distrestr.cpp tangle.cpp tbasepair.cpp tconsts.cpp telectr.cpp thbond.cpp tlennard.cpp tnonbond.cpp tspring.cpp tsystem.cpp

OBJECTS = $(SOURCES:.cpp=.o)

TARGET = QRNA

.PHONY: default parallel sequential portable portable-sequential clean

default: parallel

# Multithreaded (OpenMP), optimized for the CPU of the build machine.
parallel:
	$(CXX) $(CXXFLAGS) $(ARCH) $(OPENMP) -o $(TARGET) $(SOURCES)

# Single-threaded, optimized for the CPU of the build machine.
sequential:
	$(CXX) $(CXXFLAGS) $(ARCH) -o $(TARGET) $(SOURCES)

# Multithreaded binary that runs on any x86-64 / ARM64 CPU (e.g. to copy to other machines).
portable:
	$(CXX) $(CXXFLAGS) $(OPENMP) -o $(TARGET) $(SOURCES)

# Single-threaded binary that runs on any CPU and needs no OpenMP runtime.
portable-sequential:
	$(CXX) $(CXXFLAGS) -o $(TARGET) $(SOURCES)

clean:
	rm -f $(OBJECTS) $(TARGET)
