CXX ?= c++
CXXFLAGS ?= -std=c++17 -O3 -DNDEBUG -Wall -Wextra -pedantic
INCLUDES = -Iinclude -Ithird_party/gudhi_minimal -Ithird_party/boost_minimal
SRC = src/main.cpp src/options.cpp src/graph.cpp src/filtered_flag_graph.cpp src/io.cpp src/trim_engine.cpp src/domination_oracle.cpp src/gudhi_collapse_mode.cpp src/lower_link.cpp src/homology_oracles.cpp src/homology_delay.cpp src/rank_sweep.cpp src/general_link.cpp src/general_homology.cpp
BIN = ht_trim

all: $(BIN)

$(BIN): $(SRC)
	$(CXX) $(CXXFLAGS) $(INCLUDES) $(SRC) -o $(BIN)

clean:
	rm -f $(BIN)

.PHONY: all clean
