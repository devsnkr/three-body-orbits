# Сборка программ на CAPD. Путь к сборке CAPD — относительно этого файла.
HERE      := $(dir $(abspath $(lastword $(MAKEFILE_LIST))))
CAPD_BUILD ?= $(HERE)../../third_party/CAPD/build3
CAPD_FLAGS := $(shell $(CAPD_BUILD)/bin/capd-config --cflags --libs)
CXXFLAGS  += -ffp-contract=off -I/opt/homebrew/include
LDFLAGS   += -L/opt/homebrew/lib -lmpfr -lgmp

PROGS := rounding_test prove_orbit prove_mp

all: $(PROGS)

%: %.cpp
	$(CXX) $< -o $@ $(CXXFLAGS) $(CAPD_FLAGS) $(LDFLAGS)

clean:
	rm -f $(PROGS)
