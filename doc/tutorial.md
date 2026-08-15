# From an STL to a mesh

## Scope

Octavarium builds a hexahedral mesh around a geometry you give it as a surface
triangulation. The geometry stays embedded in the mesh rather than being fitted
by it, which is what immersed boundary methods work with. The output is an HDF5
file in the HOPR layout, which high-order DG solvers read directly, plus a VTK
for looking at it.

This document stops at the mesh. It takes you from an STL to a file the solver
will accept, and it shows you how to tell whether that file is any good. The
three decisions that actually shape your mesh are in
[The three decisions that shape a mesh](#the-three-decisions-that-shape-a-mesh);
everything before that is mechanical.

What it does not cover is the case itself: the solver's control file, the
immersed boundary setup and the STL it takes, the numerics, the time
integration. Those deserve their own tutorial and will get one.

## Building the tool

You need a Fortran compiler, HDF5 with its Fortran wrappers, which provide the
`h5fc` used to build, and GNU make.

```sh
make          # liboctavarium.a in the root, then app/octavarium
make tools    # optional, the mesh audit tools
```

`src` and `app` also build on their own, in that order, if you want the library
without the driver.

`make MODE=DEBUG` turns on bounds checking, `make OMP=1` the OpenMP paths. Both
directories have to be built with the same setting; the top-level make sees to
that on its own.

## Generating a mesh

Put your STL in `app/data/`, ASCII or binary, both are autodetected. Then edit
`app/settings.ini`:

```fortran
&INI
  folder           = "data/"
  surface_Filename = "my_geometry.stl"
  scale            = 1.0

  max_points_per_octant = 1000000      ! density criterion, off
  min_refinement_level  = 4            ! far field floor
  enable_intersection_refinement = .true.
  intersection_max_cell_size     = 0.25
/
```

```sh
cd app && ./octavarium
```

You get two files in the working directory: the HDF5 mesh, named after the STL
unless `octmesh_Filename` says otherwise, and `forest.vtk`. Setting
`vtk_binary = .true.` makes the VTK about four times smaller.

<p align="center">
  <img src="images/naca_stl.png"  width="48%" alt="The surface you supply">
  <img src="images/naca_mesh.png" width="48%" alt="A cut through the mesh built around it">
</p>

What goes in and what comes out. On the left the surface you supply, here an
aerofoil. On the right a cut through the mesh built around it: coarse far from
the body, halving as it approaches, and never more than one level of difference
between neighbours.

Two things are worth noticing in that cut. The mesh never touches the surface,
it surrounds it, which is the whole point of an embedded mesh. And the size
changes by factors of two only, in steps, because the octree can do nothing
else.

<p align="center">
  <img src="images/naca_mesh_stl.png" width="85%" alt="The leading edge, close up">
</p>

The leading edge, close up. The surface passes through the cells rather than
being fitted by them. Refinement follows curvature because that is where the
surface crosses the most cells, not because anything measures it here.

<p align="center">
  <img src="images/naca_mesh_wireframe.png" width="85%" alt="The same mesh in three dimensions">
</p>

The same mesh in three dimensions. The bands of constant size are the levels of
the octree; each interface between two of them carries the mortar faces the
solver will read.

At startup the tool measures your STL and suggests refinement targets that match
it, then tells you the cell size it will actually reach. Read those two lines
before anything else. The console also prints the element count and the number
of mortar faces at the end, which is your first sanity check.

## The three decisions that shape a mesh

### Cell sizes

The octree is dyadic and levels start at one, the root being level 1:

$$h(L) = \frac{S}{2^{\,L-1}}, \qquad S = \text{longest axis of the STL bounding box.}$$

There is no padding: the root box hugs the geometry. So compute that small table
for your own STL first, then pick two numbers from it. The far field size comes
from `min_refinement_level`, the surface size from
`intersection_max_cell_size`. The mesh lands on the first dyadic size at or
below your target, so asking for 0.30 when the ladder offers 0.44 and 0.22 gives
you 0.22.

### Refinement criteria

| key | refines | bounded |
|---|---|---|
| `intersection_max_cell_size` | every cell the surface crosses | yes, by size |
| `curvature_*` | cells near high curvature | yes, by size |
| `min_refinement_level` | the whole domain uniformly | yes, by level |
| `max_points_per_octant` | cells by STL vertex count | **no** |

The last one is the trap. It splits wherever the tessellation clusters points,
trailing edges and fillets typically, and nothing stops it. Level 15 cells,
$h \sim 10^{-4}$, have been measured on a dense STL with
`max_points_per_octant = 1`. Cells that small make the solver diverge, for the
reason explained in [Verifying a mesh](#verifying-a-mesh). For an embedded mesh,
neutralise it by setting it to a large number and drive the refinement with the
intersection criterion instead.

### Domain extent

The root box hugs the STL, so on its own it leaves no room around the geometry.
Extra root trees extend it, each a cube of the root side, in any of the six
directions. `trees_xp`, `xm`, `yp`, `ym`, `zp`, `zm` together build a
$(xm{+}1{+}xp) \times (ym{+}1{+}yp) \times (zm{+}1{+}zp)$ grid with the geometry
sitting in the master tree. A wing with seven root sides of clearance upstream
and downstream, three above the tip and two on each side:

```fortran
trees_xm = 7   trees_xp = 7
trees_ym = 0   trees_yp = 3
trees_zm = 2   trees_zp = 2
```

Hundreds of root trees generate without trouble, and the mortars across tree
seams are handled like any other non-conforming interface.

## What the solver receives

Two things, and they are the only ones that concern the mesh. The rest of a
control file is the case, not the mesh, and is out of scope here.

The first is the file itself, an HDF5 in the HOPR layout. The second is six
boundary names, one per face of the domain box, which a control file refers to
when it assigns conditions:

| name | face | name | face |
|---|---|---|---|
| `left`   | $x_{\min}$ | `right` | $x_{\max}$ |
| `front`  | $y_{\min}$ | `back`  | $y_{\max}$ |
| `bottom` | $z_{\min}$ | `top`   | $z_{\max}$ |

An embedded body is not one of them. It lives inside the domain and is handed to
the solver as its own STL, through whatever immersed boundary machinery the
solver provides.

The mortar interfaces, one big face against four small ones, encoded with the
104 and $-104$ side types, are part of the format itself. Nothing to enable.

## Verifying a mesh

**Inspect $h_{\min}$.** The audit tools in `tools/` read any HDF5 mesh in
the HOPR layout, including meshes produced by something else:

```sh
tools/degen_check  app/my_mesh.h5   # h_min, h_max, degenerate corners
tools/level_histo  app/my_mesh.h5   # cells per size
```

A healthy embedded mesh shows a handful of dyadic sizes ending at your target. A
long cascade down to tiny sizes means an unbounded criterion dug too deep.

**Run a single iteration without physics.** Take the case without IBM, a uniform
initial condition, and read the very first residual. It measures the discrete
geometry alone, it is blind to connectivity, and it grows like $1/h_{\min}^2$
because that is how machine noise in the metric terms is amplified. Measured on
a wing case, P3, Gauss, explicit:

| $h_{\min}$ | residual at iteration 0 |
|---|---|
| $0.215$ | $10^{-10}$ |
| $0.027$ | $10^{-8}$ |
| $4 \cdot 10^{-4}$ | $10^{-4}$, then divergence |

Below $10^{-8}$ you are safe. Above $10^{-6}$ your smallest cell is too small for
double precision metrics, and the fix is to coarsen the surface target, not to
change the solver.

## Troubleshooting

| what you see | where to look first |
|---|---|
| The solver diverges with an arithmetic error in a variable conversion, on a graded mesh | $h_{\min}$, with `degen_check`. Almost always an unbounded criterion that produced tiny cells. Not a mortar problem. |
| The HDF5 file is enormous | The element count. The format costs about 0.36 kB per element, always. |
| Explicit runs crawl | $h_{\min}$ again. The time step follows the smallest cell. |
| You suspect the mesh itself | `tools/`: `tiling_check` for the 2:1 balance, `side_census` for the face numbering, `mortar_audit` and `flip_audit` for connectivity against geometry. |

## Reference

`app/settings.ini` in the repository is a fully commented reference copy. Every
key it lists carries a default, so an ini that omits one still runs.
