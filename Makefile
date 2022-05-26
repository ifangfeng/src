#makefile for main, extr, phi, minitest and tinytest
CXX = clang++
CXXFLAGES = -std=c++11 -O3 -c
OBJS = mracs.o mracs_primary.o read_in_simdata.o kernel.o fourier.o

#SRCS=tool.cc support.cc
#OBJS=$(subst .cc,.o,$(SRCS))
all: mracs main count extr phi mini tiny
.PHONY: all

mracs: $(OBJS)
	$(CXX) $(OBJS) -o mracs
main: main.o kernel.o fourier.o mracs_primary.o
	$(CXX) $(CXXSTD) main.o kernel.o fourier.o mracs_primary.o -o main
count: counting.o mracs_primary.o read_in_simdata.o kernel.o fourier.o
	$(CXX) counting.o mracs_primary.o read_in_simdata.o kernel.o fourier.o -o count
extr: extract.o
	$(CXX) $(CXXSTD) extract.o -o extr
phi: phi.o kernel.o fourier.o
	$(CXX) $(CXXSTD) phi.o kernel.o fourier.o -o phi
mini: minitest.o fourier.o
	$(CXX) $(CXXSTD) minitest.o fourier.o -o mini
tiny: tinytest.cpp mracs.hpp
	$(CXX) $(CXXSTD) tinytest.cpp -o tiny

mracs.o: mracs.cpp mracs.hpp param.txt
	$(CXX) $(CXXFLAGES) mracs.cpp
mracs_primary.o: mracs_primary.cpp mracs.hpp
	$(CXX) $(CXXFLAGES) mracs_primary.cpp
read_in_simdata.o: read_in_simdata.cpp mracs.hpp
	$(CXX) $(CXXFLAGES) read_in_simdata.cpp
main.o: main.cpp mracs.hpp
	$(CXX) $(CXXFLAGES) main.cpp
counting.o: counting.cpp mracs.hpp
	$(CXX) $(CXXFLAGES) counting.cpp
extract.o: extract.cpp
	$(CXX) $(CXXFLAGES) extract.cpp
phi.o: phi.cpp mracs.hpp
	$(CXX) $(CXXFLAGES) phi.cpp
kernel.o: kernel.cpp
	$(CXX) $(CXXFLAGES) kernel.cpp
fourier.o: fourier.cpp
	$(CXX) $(CXXFLAGES) fourier.cpp
minitest.o: minitest.cpp
	$(CXX) $(CXXFLAGES) minitest.cpp

.PHONY: cleanall clean 

cleanall: clean
	rm -f mracs main extr phi mini tiny
clean:
	rm -f *.o