# Makefile — build 3 chương trình: hello (test MPI), sph_serial, sph_mpi
CXX      = g++
MPICXX   = mpic++
CXXFLAGS = -O2 -std=c++17 -Wall

all: hello sph_serial sph_mpi

hello: src/hello_mpi.cpp
	$(MPICXX) $(CXXFLAGS) -o hello src/hello_mpi.cpp

sph_serial: src/sph_serial.cpp src/*.h
	$(CXX) $(CXXFLAGS) -o sph_serial src/sph_serial.cpp

sph_mpi: src/sph_mpi.cpp src/*.h
	$(MPICXX) $(CXXFLAGS) -o sph_mpi src/sph_mpi.cpp

clean:
	rm -f hello sph_serial sph_mpi output/frame_*.csv

.PHONY: all clean
