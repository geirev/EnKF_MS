# Build paths supplied at the repository root are relative to the root.
.DEFAULT_GOAL := all
BUILD ?= build
ANALYSIS_DIR ?= ../EnKF_analysis
SAMPLING_DIR ?= ../EnKF_sampling
BINDIR ?= $(HOME)/bin
.PHONY: all multiscale libs install check clean clean-libs new source depend tags help
all multiscale libs install check clean clean-libs new source depend tags help:
	$(MAKE) -C src $@ BUILD="$(abspath $(BUILD))" ANALYSIS_DIR="$(abspath $(ANALYSIS_DIR))" \
	    SAMPLING_DIR="$(abspath $(SAMPLING_DIR))" BINDIR="$(abspath $(BINDIR))"
