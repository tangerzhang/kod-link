CXX ?= g++
CXXFLAGS ?= -O3 -std=c++17 -pthread
LDLIBS = -lz

BIN := bin/hsk
SRC := src/hsk.cpp

.PHONY: all clean

all: $(BIN)

$(BIN): $(SRC)
	$(CXX) $(CXXFLAGS) -o $@ $< $(LDLIBS)

clean:
	rm -f $(BIN)
