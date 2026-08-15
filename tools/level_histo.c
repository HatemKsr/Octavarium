/* ---------------------------------------------------------------------------
 * level_histo
 *
 * Cell-size histogram of a HOPR-style HDF5 mesh.
 *
 * Standalone mini-tool, NOT part of the build system, same family as
 * side_census, mortar_audit and flip_audit.
 *
 *   compile :  h5cc -O2 -o level_histo level_histo.c
 *   run     :  ./level_histo mesh.h5
 *
 * Bins every element by its edge length and prints one line per occupied
 * octree level, finest first. A healthy embedded mesh shows a few dyadic
 * sizes ending at the target; a long cascade down to tiny sizes means an
 * unbounded refinement criterion dug too deep.
 * ------------------------------------------------------------------------- */
#include <hdf5.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

/* Nominal root-octant side, used only to label the dyadic level of a size.
 * The printed h is the exact measured edge length either way. */
#define ROOT_SIDE 3.5

#define MAX_LEVELS   24
#define ELEM_OFFNODE 4          /* ElemInfo column: offset into the node list */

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
    double *coord = malloc(nnodes * 3 * sizeof *coord);

    if (!elem || !coord) {
        fprintf(stderr, "out of memory\n");
        return 1;
    }

    read_dataset(file, "ElemInfo",   H5T_NATIVE_INT,    elem);
    read_dataset(file, "NodeCoords", H5T_NATIVE_DOUBLE, coord);
    H5Fclose(file);

    long long count[MAX_LEVELS] = {0};
    double    size [MAX_LEVELS] = {0};

    for (hsize_t e = 0; e < nelems; ++e) {
        const int base = elem[6*e + ELEM_OFFNODE];

        /* isotropic octree cells: the x-extent is the edge length */
        double lo =  1e300;
        double hi = -1e300;

        for (int n = 0; n < 8; ++n) {
            const double c = coord[3*(base + n)];

            if (c < lo) {
                lo = c;
            }
            if (c > hi) {
                hi = c;
            }
        }

        const double h = hi - lo;

        int level = (int)floor(log2(ROOT_SIDE / h) + 0.5);

        if (level < 0) {
            level = 0;
        }
        if (level >= MAX_LEVELS) {
            level = MAX_LEVELS - 1;
        }

        count[level]++;
        size[level] = h;
    }

    printf("%s\n", argv[1]);
    for (int l = 0; l < MAX_LEVELS; ++l) {
        if (count[l]) {
            printf("  h=%.4e : %lld cells\n", size[l], count[l]);
        }
    }

    free(elem);
    free(coord);
    return 0;
}
