FC = gfortran
FFLAGS = -std=f2008 -O2 -Wall -Wextra -fcheck=all
PYTHON = python3

.DEFAULT_GOAL := mp1
.PHONY: help mp1 mp2 lofa

NETWORK = $(addprefix src/MP1/,model_types.f90 topology.f90 case_io.f90 momentum.f90 energy.f90 solver.f90 main.f90)
HOT_CHANNEL = $(addprefix src/MP2/,model_types.f90 water.f90 coolant.f90 fuel.f90 case_io.f90 solver.f90 main.f90)

help:
	@printf '%s\n' \
	  'mp1 (default)        Run the synthetic 1-D pump trip, sensitivities and refinement checks' \
	  'mp2                  Run the independent steady rod hot-channel and uncertainty cases' \
	  'lofa                 Compare the 9.4 MW one-pump experiment with the 1-D model'

mp1: build/pump_trip_1d
	OPENBLAS_NUM_THREADS=1 $(PYTHON) -m python.runs.mp1

mp2: build/hot_channel
	mkdir -p build/mp2
	$< cases/mp2/hot_channel.nml build/mp2/nominal
	@for scenario in adverse low_flow low_gap; do \
	  $< cases/mp2/hot_channel.nml build/mp2/$$scenario cases/mp2/$$scenario.nml || exit 1; \
	done

lofa: build/pump_trip_1d
	OPENBLAS_NUM_THREADS=1 $(PYTHON) -m python.runs.lofa

build/pump_trip_1d: $(NETWORK) Makefile
	mkdir -p build/network_modules
	$(FC) $(FFLAGS) -Jbuild/network_modules -o $@ $(NETWORK) -llapack -lblas

build/hot_channel: $(HOT_CHANNEL) Makefile
	mkdir -p build/mp2_modules
	$(FC) $(FFLAGS) -Jbuild/mp2_modules -o $@ $(HOT_CHANNEL)
