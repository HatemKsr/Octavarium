# Standalone audit tools (NOT linked into the mesher executable).
# All read a HOPR-style HDF5 mesh through the plain HDF5 C API, so they
# work on any compatible .h5 file, not only Octavarium output, which is
# the point: they cross-check what a solver will actually read.
#
#   replica                 rebuild a legacy VTK (ASCII or -b binary) from
#                           the .h5, visualize exactly what HORSES3D sees
#   degen_check             merged corners, h_min / h_max of the mesh
#   level_histo             cell-size histogram (one line per octree level)
#   mortar_audit            geometry of mortar groups, children order, dirs
#   flip_audit              col4 flip encoding vs actual face-frame geometry
#   side_census             GlobalSideID invariants (signs, pairs, numbering)
#   node_arrangement_census GlobalNodeIDs numbering + mortar faces per elem
#   tiling_check            strict 2:1 tiling of every mortar group
#
# Build:  make            (needs h5cc, i.e. the HDF5 C wrapper)
# Use  :  ./degen_check path/to/mesh.h5      (all tools: tool mesh.h5 [...])

TOOLS = replica degen_check level_histo mortar_audit flip_audit \
        side_census node_arrangement_census tiling_check

all: $(TOOLS)

%: %.c
	h5cc -O2 -o $@ $<
	@rm -f $@.o

clean:
	rm -f $(TOOLS) *.o
