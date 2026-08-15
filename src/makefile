# C COMPILER GIVEN BELOW
#CC=cc
CC=h5cc

# FORTRAN-90 compiler Warning option
# FC=gfortran -Wall
# FORTRAN-90 compiler given below
# FC=gfortran 
FC=h5fc
#FC=ifort -warn unused
#FC=ifort

# DEFINES
# precision and constants hold parameters only, so their objects carry no
# symbols and Apple's ranlib says so on every build. 'S' leaves the symbol
# table to the ranlib call below, which is where the flag can silence it.
# GNU ranlib neither warns nor knows the flag, hence the guard.
AR=ar rvS
ifeq ($(shell uname -s),Darwin)
    RNLIB=ranlib -no_warning_for_no_symbols
else
    RNLIB=ranlib
endif
CP=cp
RM=rm -f
MV=mv


# COMPILER FLAGS GIVEN BELOW
# make            -> optimised build
# make MODE=DEBUG -> bounds checking, warnings, no optimisation
ifeq ($(MODE),DEBUG)
    COMPILERFLAGS=-g -fcheck=all -Wall -O0
else
    COMPILERFLAGS=-O3 -g
endif

# make OMP=1 -> OpenMP build. Use the same setting for src/ and app/.
# OMP is a switch, not a thread count: set OMP_NUM_THREADS at run time.
ifneq ($(OMP),)
ifneq ($(OMP),1)
$(error OMP is a switch, not a thread count. Use OMP=1, then set OMP_NUM_THREADS at run time)
endif
COMPILERFLAGS += -fopenmp
endif
CFLAGS=$(COMPILERFLAGS)
FFLAGS=$(COMPILERFLAGS) 
PFLAGS=$(COMPILERFLAGS)
COBFLAGS=$(COMPILERFLAGS) 
CXXFLAGS=$(COMPILERFLAGS) 

# Cancel make's built-in Modula-2 rule, which would otherwise match .mod
# files and mask the .f90.o rule below.
%.o : %.mod

.SUFFIXES: .o .f90

# OBJECTS GIVEN BELOW
OBJS=precision.o\
constants.o\
BannerModule.o\
MortonModule.o\
utilities.o\
setup.o\
ResumeFileUtility.o\
GridDataClass.o\
AutoScaleModule.o\
GeomTestsModule.o\
CurvatureModule.o\
preprocess.o\
UpsampleModule.o\
stlFileUtility.o\
write_hdf5.o\
OcTreeTypes.o\
OcTreeMeshIO.o\
MeshCheckpoint.o\
OcTreeMeshModule.o


# liboctavarium.a, not octavarium.a: the lib prefix is what lets a downstream
# build link with -L<dir> -loctavarium instead of naming the archive by path.
LIBNAME=liboctavarium.a

default: octavarium

octavarium: $(OBJS)
	@echo "Building library $(LIBNAME)..."
	$(RM) ../$(LIBNAME)
	$(AR) $(LIBNAME) $(OBJS)
	$(RNLIB) $(LIBNAME)
	@echo "Moving library to main folder..."
	$(MV) $(LIBNAME) ..
	@echo "                                        "
	@echo "----------------------------------------"
	@echo " Build of library completed!!"
	@echo "----------------------------------------"
	@echo "                                        "

.f90.o:
	@echo "Compiling file:" $@
	$(FC) -c $< $(FFLAGS) $(INCLUDES) -o $@

clean:
	$(RM) *.o *.mod ../$(LIBNAME)
	$(RM) ../liboctavarium\ *.a


