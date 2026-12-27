NS3=$(shell pkg-config --cflags --libs ns3-core ns3-network ns3-mobility ns3-lr-wpan ns3-spectrum ns3-propagation)
all: sim dump bound length ns3_check
sim: src/sim.cc src/hphc.hpp
	g++ -O3 -std=c++17 -o $@ src/sim.cc
bound: src/bound.cc src/hphc.hpp
	g++ -O3 -std=c++17 -o $@ src/bound.cc
length: src/length.cc src/hphc.hpp
	g++ -O3 -std=c++17 -o $@ src/length.cc
dump: src/dump.cc src/hphc.hpp
	g++ -O2 -std=c++17 -o $@ src/dump.cc
ns3_check: src/ns3_check.cc src/hphc.hpp
	g++ -O2 -std=c++17 -o $@ src/ns3_check.cc $(NS3)
