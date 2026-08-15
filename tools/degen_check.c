/* ---------------------------------------------------------------------------
 * degen_check
 *
 * Degenerate cells and size range of a HOPR-style HDF5 mesh.
 *
 * Standalone mini-tool, NOT part of the build system, same family as
 * side_census, mortar_audit and flip_audit.
 *
 *   compile :  h5cc -O2 -o degen_check degen_check.c
 *   run     :  ./degen_check mesh.h5
 *
 * For every element it checks the eight corner node IDs for duplicates, two
 * corners collapsed onto the same node being a degenerate hexahedron, and
 * tracks the bounding-box edge lengths. Reports the count of degenerate
 * cells, the global h_min and h_max, and how many cell axes are flat. This is
 * the first thing to run when a solver diverges on a graded mesh: a tiny
 * h_min or a merged corner shows up here immediately.
 * ------------------------------------------------------------------------- */
#include <hdf5.h>
#include <stdio.h>
#include <stdlib.h>

/* ElemInfo columns: 4 = offset into the node list, 5 = one past the last. */
#define ELEM_OFFNODE 4

/* ---------------------------------------------------------------------------
 * dataset_rows
 *
 * Number of rows of a dataset. Stops the run if it is missing, since every
 * caller here needs it.
 * ------------------------------------------------------------------------- */
static hsize_t dataset_rows(hid_t f, const char *n)
{
    hid_t d = H5Dopen2(f, n, H5P_DEFAULT);

    if (d < 0) {
        fprintf(stderr, "missing dataset %s\n", n);
        exit(1);
    }

    hid_t s = H5Dget_space(d);
    hsize_t dims[2] = {0, 0};

    H5Sget_simple_extent_dims(s, dims, NULL);
    H5Sclose(s);
    H5Dclose(d);

    return dims[0];
}

/* ---------------------------------------------------------------------------
 * read_dataset
 *
 * Reads a whole dataset into a caller-provided buffer.
 * ------------------------------------------------------------------------- */
static void read_dataset(hid_t f, const char *n, hid_t t, void *b)
{
    hid_t d = H5Dopen2(f, n, H5P_DEFAULT);

    if (d < 0) {
        fprintf(stderr, "missing dataset %s\n", n);
        exit(1);
    }

    if (H5Dread(d, t, H5S_ALL, H5S_ALL, H5P_DEFAULT, b) < 0) {
        fprintf(stderr, "read of %s failed\n", n);
        exit(1);
    }

    H5Dclose(d);
}

/* ---------------------------------------------------------------------------
 * main
 * ------------------------------------------------------------------------- */
int main(int argc, char **argv)
{
    if (argc < 2) {
        fprintf(stderr, "usage: %s mesh.h5\n", argv[0]);
        return 2;
    }

    hid_t file = H5Fopen(argv[1], H5F_ACC_RDONLY, H5P_DEFAULT);

    if (file < 0) {
        fprintf(stderr, "cannot open %s\n", argv[1]);
        return 1;
    }

    const hsize_t nelems = dataset_rows(file, "ElemInfo");
    const hsize_t nnodes = dataset_rows(file, "NodeCoords");

    int    *elem  = malloc(nelems * 6 * sizeof *elem);
    int    *gnode = malloc(nnodes * sizeof *gnode);
    double *coord = malloc(nnodes * 3 * sizeof *coord);

    if (!elem || !gnode || !coord) {
        fprintf(stderr, "out of memory\n");
        return 1;
    }

    read_dataset(file, "ElemInfo",      H5T_NATIVE_INT,    elem);
    read_dataset(file, "GlobalNodeIDs", H5T_NATIVE_INT,    gnode);
    read_dataset(file, "NodeCoords",    H5T_NATIVE_DOUBLE, coord);
    H5Fclose(file);

    long long degenerate = 0;
    long long flat_axes  = 0;
    long long first_bad  = -1;
    double    hmin       = 1e300;
    double    hmax       = 0.0;

    for (hsize_t e = 0; e < nelems; ++e) {
        const int base = elem[6*e + ELEM_OFFNODE];

        /* any two of the eight corners sharing a node ID => degenerate */
        for (int a = 0; a < 8; ++a) {
            for (int b = a + 1; b < 8; ++b) {
                if (gnode[base + a] == gnode[base + b]) {
                    ++degenerate;
                    if (first_bad < 0) {
                        first_bad = (long long)e + 1;
                    }
                    a = b = 8;   /* count each cell once */
                }
            }
        }

        /* bounding-box edge length per axis */
        double lo[3] = { 1e300,  1e300,  1e300};
        double hi[3] = {-1e300, -1e300, -1e300};

        for (int n = 0; n < 8; ++n) {
            for (int a = 0; a < 3; ++a) {
                const double c = coord[3*(base + n) + a];

                if (c < lo[a]) {
                    lo[a] = c;
                }
                if (c > hi[a]) {
                    hi[a] = c;
                }
            }
        }

        for (int a = 0; a < 3; ++a) {
            const double h = hi[a] - lo[a];

            if (h < hmin) {
                hmin = h;
            }
            if (h > hmax) {
                hmax = h;
            }
            if (h <= 0.0) {
                ++flat_axes;
            }
        }
    }

    printf("%-40s elems %8llu  h_min %.3e  h_max %.3e  "
           "degenerate %lld (first elem %lld)  flat-axis %lld\n",
           argv[1], (unsigned long long)nelems, hmin, hmax,
           degenerate, first_bad, flat_axes);

    free(elem);
    free(gnode);
    free(coord);
    return 0;
}
