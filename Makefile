#makefile for main, extr, phi, minitest and tinytest
CXX = clang++
CXXSTD = -std=c++11
CXXFLAGES = -std=c++11 -O3 -c


#SRCS=tool.cc support.cc
#OBJS=$(subst .cc,.o,$(SRCS))
all: main extr phi mini tiny
.PHONY: all

main: main.o kernel.o fourier.o
	$(CXX) $(CXXSTD) main.o kernel.o fourier.o -o main
extr: extract.o
	$(CXX) $(CXXSTD) extract.o -o extr
phi: phi.o kernel.o fourier.o
	$(CXX) $(CXXSTD) phi.o kernel.o fourier.o -o phi
mini: minitest.o fourier.o
	$(CXX) $(CXXSTD) minitest.o fourier.o -o mini
tiny: tinytest.cpp mracs.hpp
	$(CXX) $(CXXSTD) tinytest.cpp -o tiny

main.o: main.cpp mracs.hpp
	$(CXX) $(CXXFLAGES) main.cpp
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
	rm -f main extr phi mini tiny
clean:
	rm -f *.o