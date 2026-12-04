CXX ?= g++
CXXFLAGS ?= -std=c++20 -O3 -Wall -Wextra

BINARIES := compute_edit_distance syri_to_cigar bigbed_to_cigar cigar_inversions

all: $(BINARIES)

%: %.cpp helpers.hpp
	$(CXX) $(CXXFLAGS) -o $@ $<

clean:
	rm -f $(BINARIES)

.PHONY: all clean

bigbed_to_cigar: bigbed_to_cigar.cpp helpers.hpp
	$(CXX) $(CXXFLAGS) -o $@ $< -lz
