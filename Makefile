# Top-level wrapper. The real build lives in src/, which produces the library,
# and app/, which links the driver against it. Both accept MODE and OMP, and
# both must be built with the same settings.
#
#   make              optimised library and driver
#   make MODE=DEBUG   bounds checking, warnings, no optimisation
#   make OMP=1        OpenMP paths, set OMP_NUM_THREADS at run time
#   make tools        the standalone mesh audit utilities
#   make test         build, then run the quick regression cases
#   make clean        objects, modules, the archive and the driver

MAKEFLAGS += --no-print-directory
PASS = MODE=$(MODE) OMP=$(OMP)

.PHONY: default lib driver tools test clean

default: driver

lib:
	$(MAKE) -C src $(PASS)

driver: lib
	$(MAKE) -C app $(PASS)

tools:
	$(MAKE) -C tools

test: driver
	./tests/validate.sh --quick

clean:
	$(MAKE) -C src clean
	$(MAKE) -C app clean
	$(MAKE) -C tools clean
