CXX ?= g++
CXXFLAGS ?= -O2 -std=c++17 -fopenmp

all: bin/mc_pose bin/mc_path bin/mc_endpoint

bin/mc_pose: src/mc_pose.cpp
	$(CXX) $(CXXFLAGS) $< -o $@

bin/mc_path: src/mc_path.cpp
	$(CXX) $(CXXFLAGS) $< -o $@

bin/mc_endpoint: src/mc_endpoint.cpp
	$(CXX) $(CXXFLAGS) $< -o $@

clean:
	rm -f bin/mc_pose bin/mc_path bin/mc_endpoint

.PHONY: all clean
