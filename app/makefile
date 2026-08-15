# FORTRAN-90 compiler given below
# FC=gfortran
FC=h5fc
# DEFINES
RM=rm -f

# LINKER GIVEN BELOW
LD=gfortran


# COMPILER FLAGS GIVEN BELOW
ifeq ($(MODE),DEBUG)
    COMPILERFLAGS=-g -fcheck=all -Wall -O0
else
    COMPILERFLAGS=-O3 -fbounds-check
endif

# make OMP=1 -> OpenMP build. Must match the setting used for ../src.
# OMP is a switch, not a thread count: set OMP_NUM_THREADS at run time.
ifneq ($(OMP),)
ifneq ($(OMP),1)
$(error OMP is a switch, not a thread count. Use OMP=1, then set OMP_NUM_THREADS at run time)
endif
COMPILERFLAGS += -fopenmp
endif
FFLAGS=$(COMPILERFLAGS)
CFLAGS=$(COMPILERFLAGS)

# INCLUDE SEARCH PATH GIVEN BELOW
LIBDIR=../
INCLUDES=../src/
# short form, made possible by the lib prefix on the archive name
LIBRARIES=-loctavarium


.SUFFIXES: .o .f90

# OBJECTS TO COMPILE
OBJS=main.o

default: octavarium

octavarium: $(OBJS)
	@echo "Building octavarium..."
	$(RM) octavarium
	$(FC) $(CFLAGS) -L$(LIBDIR) -o octavarium $(OBJS) $(LIBRARIES)
	$(RM) $(OBJS)
	@echo "----------------------------------------"
	@echo "   Build completed!!                    "
	@echo "----------------------------------------"

.f90.o:
	@echo "Compiling file:" $@
	$(FC) -c $< $(CFLAGS) -I$(INCLUDES)

clean:
	$(RM) $(OBJS) octavarium
	$(RM) octavarium\ *

