CXX=mpicxx

CXXFLAGS= -std=c++17 -ggdb -O0

CPPFLAGS=-I/opt/octave_file_io/1.0.91/include/ \
-I/opt/nanoshaper/src \
-I../include -I../addons \
-I/opt/bimpp/include \
-I/opt/local/include \
-DHAVE_OCTAVE_44 -DOMPI_SKIP_MPICXX -DBIM_TIMING -DUSE_MPI

LDFLAGS=-L/opt/octave_file_io/1.0.91/lib \
-L/opt/local/lib \
-L/opt/nanoshaper/build_lib\
-L/opt/bimpp_ngpb/lib \
-Wl,-rpath,/opt/nanoshaper/build_lib \
-Wl,-rpath,/opt/bimpp_ngpb/lib  \
-Wl,-rpath,/opt/octave_file_io/1.0.91/lib

LIBS=-lNanoShaper -lbim -lbimmumps -lbimlis -lbimp4est -lbimlinalg -llis -ldmumps -lmumps_common \
-lscotcherr -lbz2 -lmpi_usempif08 -lmpi_usempi_ignore_tkr -lmpi_mpifh -lmpi -lp4est -lsc

include local_settings.mk

# Two binaries: ngpb (classic solver) and ngpb_membrane (membrane, PBC and
# applied potential). Each driver holds its own main (); the membrane sources
# are linked into ngpb_membrane only.
DRIVERS  = poisson_boltzmann.cpp ngpb_membrane.cpp
MEM_SRCS = $(wildcard pb_membrane*.cpp pb_pbc*.cpp)
CORE_OBJS = $(patsubst %.cpp, %.o, $(filter-out $(DRIVERS) $(MEM_SRCS), $(wildcard *.cpp)))
MEM_OBJS  = $(patsubst %.cpp, %.o, $(MEM_SRCS))

all : ngpb ngpb_membrane

%.o : %.cpp
	$(CXX) -c $(CXXFLAGS) $(CPPFLAGS) $<

ngpb : poisson_boltzmann.o $(CORE_OBJS)
	$(CXX) $(CXXFLAGS) $(LDFLAGS) $^ -o $@ $(LIBS)

ngpb_membrane : ngpb_membrane.o $(CORE_OBJS) $(MEM_OBJS)
	$(CXX) $(CXXFLAGS) $(LDFLAGS) $^ -o $@ $(LIBS)

.PHONY : clean distclean

clean :
	$(RM) *.o

distclean : clean
	$(RM) ngpb ngpb_membrane


