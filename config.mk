# Shared application configuration; compatible with EnKF_analysis and EnKF_sampling.
.DEFAULT_GOAL := all
COMPILER ?= gnu
DEBUG ?= 0
OPENMP ?= 1
SHOW_OPTIONS ?= 1
ifdef GFORTRAN
ifeq ($(GFORTRAN),1)
  COMPILER := gnu
else ifeq ($(GFORTRAN),0)
  COMPILER := nvhpc
else
  $(error GFORTRAN must be 0 or 1)
endif
endif

ifeq ($(COMPILER),gnu)
  ifeq ($(origin FC),default)
    FC := gfortran
  endif
  REALFLAGS := -fdefault-real-8 -fdefault-double-8
  OPT_FLAGS := -O2 -g
  DEBUG_FLAGS := -O0 -g -fcheck=all -ffpe-trap=invalid,zero,overflow -Wall -Wextra -fbacktrace
  OMPFLAGS := -fopenmp
else ifeq ($(COMPILER),nvhpc)
  ifeq ($(origin FC),default)
    FC := nvfortran
  endif
  REALFLAGS := -r8
  OPT_FLAGS := -O2 -g -Mpreprocess -Mlarge_arrays
  DEBUG_FLAGS := -O0 -g -Mpreprocess -Mlarge_arrays -Mbounds -traceback -Ktrap=divz,inv,ovf
  OMPFLAGS := -mp
else
  $(error COMPILER must be gnu or nvhpc)
endif
ifeq ($(DEBUG),0)
  FFLAGS ?= $(OPT_FLAGS)
else ifeq ($(DEBUG),1)
  FFLAGS ?= $(DEBUG_FLAGS)
else
  $(error DEBUG must be 0 or 1)
endif
ifeq ($(OPENMP),0)
  OMPFLAGS :=
else ifneq ($(OPENMP),1)
  $(error OPENMP must be 0 or 1)
endif
CF90 ?= $(FC)
LD = $(CF90)
BUILD ?= ../build
builddir := $(abspath $(BUILD))
BINDIR ?= $(HOME)/bin
ANALYSIS_DIR ?= ../../EnKF_analysis
SAMPLING_DIR ?= ../../EnKF_sampling
analysisdir := $(abspath $(ANALYSIS_DIR))
samplingdir := $(abspath $(SAMPLING_DIR))
analysisbuild := $(builddir)/deps/analysis
samplingbuild := $(builddir)/deps/sampling
analysislib := $(analysisbuild)/libenkfanalysis.a
samplinglib := $(samplingbuild)/libsampling.a
LIBS ?= -llapack -lblas -lfftw3
DEFINES = $(CPPFLAGS) $(CPPARCH) $(CPPMODEL)
COMPILE_FLAGS = $(FFLAGS) $(REALFLAGS) $(OMPFLAGS) $(DEFINES) $(F90FLG)
LINK_FLAGS = $(FFLAGS) $(REALFLAGS) $(OMPFLAGS) $(LINKFLAGS) $(LDFLAGS)

.PHONY: help options FORCE
help:
	@printf '%s\n' 'EnKF_MS compilation options' \
	    '  COMPILER=gnu|nvhpc    Fortran compiler family' \
	    '  GFORTRAN=1|0         Alternative compiler selector' \
	    '  CF90=PATH            Compiler executable' \
	    '  DEBUG=0|1            Optimized or checked build' \
	    '  OPENMP=0|1           Enable OpenMP (default 1)' \
	    '  BUILD=PATH           Build directory' \
	    '  BINDIR=PATH          Executable installation directory' \
	    '  ANALYSIS_DIR=PATH    EnKF_analysis checkout' \
	    '  SAMPLING_DIR=PATH    EnKF_sampling checkout' \
	    '  FFLAGS/CPPFLAGS/F90FLG/LDFLAGS/LIBDIR/LIBS: overrides' \
	    '  make all | install | check | clean | clean-libs | new | help' \
	    '' 'Selected settings:' '  COMPILER=$(COMPILER) CF90=$(CF90)' \
	    '  DEBUG=$(DEBUG) OPENMP=$(OPENMP)' '  BUILD=$(builddir)' \
	    '  ANALYSIS_DIR=$(analysisdir)' '  SAMPLING_DIR=$(samplingdir)' \
	    '  COMPILE_FLAGS=$(COMPILE_FLAGS)' '  LIBS=$(LIBS)'
ifeq ($(SHOW_OPTIONS),1)
options: help
endif
$(builddir):
	@mkdir -p "$@"
