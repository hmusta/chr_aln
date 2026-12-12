CXX ?= g++
CXXFLAGS ?= -std=c++20 -O3 -Wall -Wextra
# with matplotlib and numpy
PYTHON ?= python3.11

BINARIES := compute_edit_distance syri_to_cigar bigbed_to_cigar cigar_inversions

# Each script writes its PDF and an SVG of the same name, and plot_est.py also writes
# plot_est_tools.pdf and .svg
PLOTS := plot_est.pdf context_locality.pdf plot_alpha.pdf plot_alpha_kmask.pdf
PLOT_FILES := $(PLOTS) $(PLOTS:.pdf=.svg) plot_est_tools.pdf plot_est_tools.svg

all: $(BINARIES)

plots: $(PLOTS)

%: %.cpp helpers.hpp
	$(CXX) $(CXXFLAGS) -o $@ $<

%.pdf: %.py
	$(PYTHON) $<

# The simulations that the plots load, which are only run again when what they are from
# changes: simulate.py, and plot_complexity.py, which has the settings of the tools
SIMULATIONS := simulations.pkl simulate.py
simulations.pkl: simulate.py plot_complexity.py
	$(PYTHON) simulate.py

# The score models that the plots load, which are only compiled again when what they are
# from changes: score_models.py, which has their alphas, and compare_alphas.py, which
# compiles print_score_model.cpp with the sources of chr_aln, which have the alpha of
# helpers_seq_enc.h
SCORE_MODELS := score_models.pkl score_models.py
score_models.pkl: score_models.py compare_alphas.py print_score_model.cpp $(wildcard ../*.h ../*.hpp) \
		../chaining_score_model.cpp ../helpers.cpp
	$(PYTHON) score_models.py

plot_est.pdf: $(SIMULATIONS)
context_locality.pdf: plot_complexity.py $(SIMULATIONS)
plot_alpha.pdf: plot_complexity.py $(SIMULATIONS) $(SCORE_MODELS)
plot_alpha_kmask.pdf: plot_complexity.py plot_alpha.py $(SIMULATIONS) $(SCORE_MODELS)

clean:
	rm -f $(BINARIES) $(PLOT_FILES) simulations.pkl simulations.pkl.tmp score_models.pkl score_models.pkl.tmp

.PHONY: all plots clean

bigbed_to_cigar: bigbed_to_cigar.cpp helpers.hpp
	$(CXX) $(CXXFLAGS) -o $@ $< -lz
