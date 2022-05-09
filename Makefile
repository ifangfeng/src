#makefile for main, extr, phi, minitest and tinytest
CXX = clang++
CXXFLAGES = -std=c++11


#SRCS=tool.cc support.cc
#OBJS=$(subst .cc,.o,$(SRCS))
all: main extr phi mini tiny
.PHONY: all

main: main.o kernel.o fourier.o
	$(CXX) $(CXXFLAGES) main.o kernel.o fourier.o -o main
extr: extract.o
	$(CXX) $(CXXFLAGES) extract.o -o extr
phi: phi.o kernel.o fourier.o
	$(CXX) $(CXXFLAGES) phi.o kernel.o fourier.o -o phi
mini: minitest.o fourier.o
	$(CXX) $(CXXFLAGES) minitest.o fourier.o -o mini
tiny: tinytest.cpp mracs.hpp
	$(CXX) $(CXXFLAGES) tinytest.cpp -o tiny

main.o: main.cpp mracs.hpp
	$(CXX) $(CXXFLAGES) -c main.cpp
extract.o: extract.cpp
	$(CXX) $(CXXFLAGES) -c extract.cpp
phi.o: phi.cpp mracs.hpp
	$(CXX) $(CXXFLAGES) -c phi.cpp
kernel.o: kernel.cpp
	$(CXX) $(CXXFLAGES) -c kernel.cpp
fourier.o: fourier.cpp
	$(CXX) $(CXXFLAGES) -c fourier.cpp
minitest.o: minitest.cpp
	$(CXX) $(CXXFLAGES) -c minitest.cpp

.PHONY: cleanall clean 

cleanall: clean
	rm -f main extract phi mini tiny
clean:
	rm -f *.o