<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)"  srcset="doc/images/banner-dark.png">
    <source media="(prefers-color-scheme: light)" srcset="doc/images/banner-light.png">
    <img alt="Octavarium" width="760" src="doc/images/banner-light.png">
  </picture>
</p>

<p align="center">
  <a href="LICENSE"><img alt="MIT License" src="https://img.shields.io/badge/License-MIT-blue.svg"></a>
  <a href="https://doi.org/10.20868/UPM.thesis.91913"><img alt="DOI" src="https://img.shields.io/badge/DOI-10.20868%2FUPM.thesis.91913-blue.svg"></a>
</p>

# Octavarium

Octavarium is a hexahedral mesh generator based on an adaptive forest of
octrees. It builds a mesh around a geometry given as a surface triangulation,
without fitting the mesh to it. The geometry stays embedded in the refined
forest, which is what immersed boundary methods work with. Cells refine
adaptively near the surface, the forest is balanced so that neighbours never
differ by more than one level, and mortar connectivity is written for the
non-conforming interfaces this leaves behind.

Elements are trilinear hexahedra, so nothing about the mesh itself is tied to a
particular discretisation order. The HDF5 output follows the layout defined by
[HOPR][hopr], which high-order DG solvers such as [HORSES3D][horses3d] read
directly. A VTK file is written alongside for visualisation.

## Quick start

```sh
make                # liboctavarium.a, then the driver in app/
cd app && ./octavarium
```

`octavarium` takes its settings from `settings.ini`: which STL to read, where to
find it, and what to write. It produces an HDF5 mesh and a VTK file in the
current directory. The HDF5 is named after the STL unless `octmesh_Filename`
says otherwise. A sample surface ships with the repository, so the commands
above run as they are.

At startup it measures the STL and suggests refinement targets to match, then
states the cell size it will actually reach.

`make MODE=DEBUG` turns on bounds checking, `make OMP=1` the OpenMP paths. The
top-level make passes either down to both directories, which have to agree.
`make tools` builds the audit utilities, `make test` runs the quick cases.

## Requirements

A Fortran compiler, [HDF5](https://www.hdfgroup.org) with its Fortran wrappers
(they provide the `h5fc` used to build), and GNU make. OpenMP is optional.

## What it does

Three refinement criteria, independent of each other, and they stack.

- **Point density.** A cell splits while it holds more than
  `max_points_per_octant` surface points.
- **Surface intersection.** Every cell a triangle crosses splits down to a
  target size. This one is bounded, and it does not care how the STL happens to
  be sampled.
- **Curvature.** Extra depth where the surface bends, driven by a per-vertex
  angular estimator.

2:1 balance is then enforced across every face, tree boundaries included, and
mortar connectivity is built for the interfaces that remain. Extra root trees
can be added on any of the six sides, to push the domain out beyond the
geometry.

Binary STL, upsampling, a reloadable checkpoint, deterministic OpenMP and Morton
numbering are all there too. `app/settings.ini` lists every key with its
default.

## Also in this repository

[`doc/`](doc) walks through building a mesh from an STL and checking it is
sound. [`tools/`](tools) holds
standalone C utilities that audit any hexahedral mesh in the HOPR format, not
only Octavarium's own output.

## Authors & origin

Octavarium began as an STL-embedding prototype by **Marta Cordero-Gracia** and
**Mariola Gómez** (Numath, Universidad Politécnica de Madrid). **Hatem
Kessasra** built the rest, in 2022 and 2023 as doctoral work on mesh
adaptation, then took it further in 2026. The thesis documents version 1; the
code has moved on since. See [`AUTHORS`](AUTHORS) for the breakdown.

## License

MIT. See [`LICENSE`](LICENSE).

[hopr]:     https://hopr.readthedocs.io
[horses3d]: https://github.com/loganoz/horses3d
