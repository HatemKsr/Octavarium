# Mesh audit tools

Standalone diagnostics for hexahedral meshes in the HOPR format. They read any
such `.h5` through the plain HDF5 C API, not only Octavarium's output, which is
the point: they cross-check what a solver will actually read. The format also
covers tetrahedra, pyramids and prisms; these tools do not, they assume eight
nodes per element.

**Not part of the build or the CI.** Run them by hand when inspecting a mesh:

```sh
make                        # builds every tool (needs h5cc, the HDF5 C wrapper)
./degen_check  mesh.h5
./replica      mesh.h5 out.vtk
```

## Visualisation

| Tool | What it does |
|------|--------------|
| `replica` | Rebuild a legacy VTK (`-b` for binary) from the `.h5` itself. Shows exactly what the solver reads, not the mesher's own VTK writer. |

## Geometry / cell health

| Tool | What it does |
|------|--------------|
| `degen_check` | Merged corners (degenerate cells) and `h_min` / `h_max`. First thing to run when a solver diverges on a graded mesh. |
| `level_histo` | Cell-size histogram. A healthy embedded mesh has a few dyadic sizes ending at the target; a long cascade to tiny sizes means an unbounded criterion dug too deep. |

## Mortar connectivity

| Tool | What it does |
|------|--------------|
| `tiling_check` | Every mortar group's 4 children tile the master face exactly (2:1 balance, half-size, quadrant cover). |
| `mortar_audit` | Geometric direction of each master face and the children's quadrant order. |
| `flip_audit` | The encoded `col4` flip vs the face-frame geometry. |

## Numbering (SideID / NodeID)

| Tool | What it does |
|------|--------------|
| `side_census` | GlobalSideID invariants: signs per row type, 1x/2x multiplicity, first-occurrence monotonicity, range vs `nUniqueSides`. |
| `node_arrangement_census` | GlobalNodeID numbering + coordinate consistency, and the mortar arrangement per element. |

## Typical workflow

When a mesh misbehaves in the solver:

1. `degen_check` + `level_histo` **first**: `h_min` and the size distribution
   (most graded-mesh crashes trace back here).
2. If the geometry is clean: `tiling_check` + `side_census`, for connectivity and
   numbering integrity.
3. Pointed cases: `mortar_audit`, `flip_audit`.
