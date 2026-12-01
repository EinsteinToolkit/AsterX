# Standalone build of the HydroDiskIDX seed-field normalization tool.
#
#   make                 serial build
#   make OPENMP=1        threaded build (needs an OpenMP-capable compiler;
#                        on macOS: brew install libomp, then
#                        make OPENMP=1 OMPFLAGS="-Xpreprocessor -fopenmp -lomp")
#   make clean
#
# No Cactus configuration is needed: shim/cctk.h stands in for the flesh header
# and is found ahead of it because -Ishim comes first.

CXX      ?= g++
CXXFLAGS ?= -O2 -std=c++17 -Wall -Wextra -Wno-unused-parameter
OMPFLAGS ?= -fopenmp

INCLUDES = -Ishim -I../src

ifdef OPENMP
CXXFLAGS += $(OMPFLAGS)
endif

# HDF5 is needed only by --output-file. It is enabled automatically when h5cc
# is on PATH; force it off with HDF5=0, or point at a specific install with
#   make HDF5_PREFIX=/path/to/hdf5
HDF5 ?= 1
ifeq ($(HDF5),1)
HDF5_PREFIX ?= $(patsubst %/bin/,%,$(dir $(shell command -v h5cc 2>/dev/null)))
ifneq ($(HDF5_PREFIX),)
CXXFLAGS += -DHAVE_HDF5 -I$(HDF5_PREFIX)/include
LDLIBS   += -L$(HDF5_PREFIX)/lib -lhdf5
endif
endif

TARGET = hydrodisk_bnorm
SRC    = hydrodisk_bnorm.cxx
DEPS   = shim/cctk.h ../src/diskid.hxx ../src/torus_impl.hxx \
         ../src/bfield_impl.hxx

all: $(TARGET)

$(TARGET): $(SRC) $(DEPS)
	$(CXX) $(CXXFLAGS) $(INCLUDES) -o $@ $(SRC) $(LDLIBS) -lm

clean:
	rm -f $(TARGET)

.PHONY: all clean
