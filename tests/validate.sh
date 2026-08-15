#!/usr/bin/env bash
#==============================================================================
# validate.sh, standalone regression check for Octavarium
#==============================================================================
#
# Builds the mesher and generates a set of reference meshes, asserting the
# element and unique-node counts against hard-coded golden values. These
# values are deterministic properties of the octree given a fixed STL and
# settings; any code change that alters them is caught here.
#
#   ./tests/validate.sh            # run every case
#   ./tests/validate.sh --quick    # skip the heavy (multi-minute) cases
#
# Requires: gfortran (or F2008 compiler) + HDF5 with h5fc, make.
# Self-contained: uses only the STLs shipped in app/data/ (wing-ASCII for
# the light forest-layout cases, ONERA M6 for the heavy intersection case).
#------------------------------------------------------------------------------
set -u

MODE="full"
[ "${1:-}" = "--quick" ] && MODE="quick"

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
STL="wing-ASCII.stl"                 # the light, self-contained reference STL
PASS=0; FAIL=0; CASE=0
FAILED=""

# --- build -------------------------------------------------------------------
echo "==== building ===="
( cd "$ROOT/src"  && make clean >/dev/null 2>&1 && make ) || { echo "library build FAILED"; exit 1; }
( cd "$ROOT/app" && make clean >/dev/null 2>&1 && make ) || { echo "driver build FAILED";  exit 1; }

# Preserve the committed reference settings.ini: cases overwrite it, we
# restore it on exit so a validation run never dirties the working tree.
INI="$ROOT/app/settings.ini"
INI_BAK="$(mktemp)"
[ -f "$INI" ] && cp "$INI" "$INI_BAK"
restore_ini() { [ -f "$INI_BAK" ] && cp "$INI_BAK" "$INI" && rm -f "$INI_BAK"; }
trap restore_ini EXIT

# --- settings.ini writer -----------------------------------------------------
# Every field at its coded default; a case overrides only what it announces.
emit_ini() {
    cat > "$ROOT/app/settings.ini" <<EOF
&INI
    folder = "data/"
    surface_Filename = "$STL"
    octmesh_Filename = "for.h5"
    write_vtk  = .false.
    write_hdf5 = .false.
    vtk_binary = .false.
    max_points_per_octant = ${MAX_POINTS:-1}
    trees_xp = ${TREES_XP:-0}
    trees_xm = ${TREES_XM:-0}
    trees_yp = ${TREES_YP:-0}
    trees_ym = ${TREES_YM:-0}
    trees_zp = ${TREES_ZP:-0}
    trees_zm = ${TREES_ZM:-0}
    min_refinement_level = ${MIN_REFLEVEL:-0}
    save_mesh   = .false.
    reload_mesh = .false.
    enable_curvature_refinement    = .false.
    enable_stl_upsampling          = .false.
    auto_scale_defaults            = .false.
    enable_intersection_refinement = ${ENABLE_INTERSECTION:-.false.}
    intersection_max_cell_size     = ${INTER_SIZE:-0.0}
/
EOF
}

reset_case() {
    TREES_XP=0; TREES_XM=0; TREES_YP=0; TREES_YM=0; TREES_ZP=0; TREES_ZM=0
    MIN_REFLEVEL=0
    MAX_POINTS=1
    ENABLE_INTERSECTION=".false."; INTER_SIZE=0.0
}

# run_case NAME EXPECT_ELEMS EXPECT_NODES HEAVY TIMEOUT
run_case() {
    name="$1"; ee="$2"; en="$3"; heavy="$4"; t="$5"
    CASE=$((CASE + 1))
    if [ "$MODE" = "quick" ] && [ "$heavy" = "1" ]; then
        echo "SKIP (quick): $name"; return
    fi
    echo "---- $name ----"
    emit_ini
    log="$ROOT/app/case_${CASE}.log"
    ( cd "$ROOT/app" && rm -f for.h5 forest.vtk forest.oct && ./octavarium ) > "$log" 2>&1
    if [ $? -ne 0 ]; then echo "  run FAILED, see $log"; FAIL=$((FAIL+1)); FAILED="$FAILED|$name"; return; fi
    el=$(grep 'Number of elements' "$log" | tail -1 | grep -oE '[0-9]+' | tail -1)
    nd=$(grep 'Number of nodes'    "$log" | tail -1 | grep -oE '[0-9]+' | tail -1)
    echo "  got: $el el / $nd nodes   (expected $ee / $en)"
    if [ "$el" = "$ee" ] && [ "$nd" = "$en" ]; then
        echo "  PASS"; PASS=$((PASS+1)); rm -f "$log"
    else
        echo "  FAIL"; FAIL=$((FAIL+1)); FAILED="$FAILED|$name"
    fi
}

echo "==== running cases (mode: $MODE) ===="

reset_case; TREES_XP=1
run_case "wing trees_xp=1"     162199 257174 0 120

reset_case; TREES_YM=1
run_case "wing trees_ym=1"     163004 258259 0 120

reset_case; TREES_YP=1
run_case "wing trees_yp=1"     165503 261110 0 120

reset_case; TREES_ZP=1
run_case "wing trees_zp=1"     162192 257167 0 120

# heavy: embedded intersection refinement on the ONERA M6 wing (surface
# coverage). Density criterion off; intersection alone drives the surface.
reset_case; MAX_POINTS=1000000
ENABLE_INTERSECTION=".true."; INTER_SIZE=0.02
STL="oneram6_surface.stl"
run_case "ONERA M6 intersection 0.02" 13000 17102 1 300
STL="wing-ASCII.stl"

echo
echo "==== $PASS passed, $FAIL failed ===="
if [ "$FAIL" -ne 0 ]; then
    echo "failed:${FAILED}"
    exit 1
fi
