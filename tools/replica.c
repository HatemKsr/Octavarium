/* ---------------------------------------------------------------------------
 * replica
 *
 * Rebuild a legacy VTK file from an Octavarium HDF5 mesh (for.h5).
 * Standalone mini-tool, NOT part of the build system.
 *
 *   compile :  h5cc -O2 -o replica replica.c
 *   run     :  ./replica [-b] for.h5 [out.vtk]   (default out: replica.vtk)
 *              -b writes legacy BINARY VTK (big-endian, ~4x smaller),
 *              same mesh as the ASCII output
 *
 * Reads the HOPR-style datasets written by writeforest_HDF5
 * (NodeCoords, GlobalNodeIDs + the Ngeo/nElems/nNodes/nUniqueNodes
 * attributes), rebuilds the unique point cloud, and writes a legacy ASCII
 * VTK unstructured grid of hexahedra (CELL_TYPES 12).
 *
 * Two conventions handled on the way out:
 *  - node order: the file stores the 8 nodes of each element in HOPR
 *    tensor-product order (i,j,k); VTK_HEXAHEDRON wants the cyclic corner
 *    order -> permutation [0,1,3,2,4,5,7,6] (the inverse of the writer's
 *    3<->4 / 7<->8 swap).
 *  - coordinates: written AS STORED in the file, i.e. already multiplied
 *    by the settings.ini `scale` factor (default 1.0). The project's own
 *    forest.vtk writes RAW coordinates instead, so this tool's output
 *    matches forest.vtk geometry only for scale = 1.0.
 * ------------------------------------------------------------------------- */
#include <hdf5.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* legacy binary VTK is big-endian; swap on little-endian hosts */
static int host_is_le(void)
{
    const int one = 1;

    return *(const char *)&one;
}

static void put_be32(FILE *f, int v)
{
    unsigned char b[4];
    unsigned int u = (unsigned int)v;

    b[0] = u >> 24;
    b[1] = u >> 16;
    b[2] = u >> 8;
    b[3] = u;
    fwrite(b, 1, 4, f);
}

static void put_be64f(FILE *f, double v)
{
    unsigned char b[8];

    memcpy(b, &v, 8);
    if (host_is_le())
        for (int i = 0; i < 4; ++i) {
            unsigned char t = b[i];

            b[i] = b[7-i];
            b[7-i] = t;
        }
    fwrite(b, 1, 8, f);
}

static int read_int_attr(hid_t file, const char *name)
{
    int v = 0;
    hid_t a = H5Aopen(file, name, H5P_DEFAULT);

    if (a < 0) {
        fprintf(stderr, "missing attribute %s\n", name);
        exit(1);
    }
    H5Aread(a, H5T_NATIVE_INT, &v);
    H5Aclose(a);
    return v;
}

static void read_dataset(hid_t file, const char *name, hid_t memtype, void *buf)
{
    hid_t d = H5Dopen2(file, name, H5P_DEFAULT);

    if (d < 0) {
        fprintf(stderr, "missing dataset %s\n", name);
        exit(1);
    }
    if (H5Dread(d, memtype, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf) < 0) {
        fprintf(stderr, "read of %s failed\n", name);
        exit(1);
    }
    H5Dclose(d);
}

int main(int argc, char **argv)
{
    int binary = 0, argi = 1;

    if (argc > argi && strcmp(argv[argi], "-b") == 0) {
        binary = 1;
        ++argi;
    }
    if (argc <= argi) {
        fprintf(stderr, "usage: %s [-b] for.h5 [out.vtk]\n", argv[0]);
        return 2;
    }
    const char *in  = argv[argi];
    const char *out = (argc > argi + 1) ? argv[argi + 1] : "replica.vtk";

    hid_t file = H5Fopen(in, H5F_ACC_RDONLY, H5P_DEFAULT);

    if (file < 0) {
        fprintf(stderr, "cannot open %s\n", in);
        return 1;
    }

    const int ngeo    = read_int_attr(file, "Ngeo");
    const int nelems  = read_int_attr(file, "nElems");
    const int nnodes  = read_int_attr(file, "nNodes");
    const int nunique = read_int_attr(file, "nUniqueNodes");

    if (ngeo != 1) {
        fprintf(stderr, "Ngeo=%d unsupported (need 1)\n", ngeo);
        return 1;
    }
    if (nnodes != 8 * nelems) {
        fprintf(stderr, "nNodes=%d != 8*nElems=%d\n", nnodes, 8 * nelems);
        return 1;
    }

    double *coords = malloc((size_t)nnodes * 3 * sizeof *coords);
    int    *gid    = malloc((size_t)nnodes * sizeof *gid);

    if (!coords || !gid) {
        fprintf(stderr, "out of memory\n");
        return 1;
    }
    read_dataset(file, "NodeCoords",    H5T_NATIVE_DOUBLE, coords);
    read_dataset(file, "GlobalNodeIDs", H5T_NATIVE_INT,    gid);
    H5Fclose(file);

    /* unique point cloud: GlobalNodeIDs are 1-based, duplicates carry
     * identical coordinates, so last-write-wins is fine */
    double *pts = malloc((size_t)nunique * 3 * sizeof *pts);

    if (!pts) {
        fprintf(stderr, "out of memory\n");
        return 1;
    }
    for (int i = 0; i < nnodes; ++i) {
        const int u = gid[i] - 1;

        if (u < 0 || u >= nunique) {
            fprintf(stderr, "GlobalNodeID %d out of range [1,%d]\n", gid[i], nunique);
            return 1;
        }
        pts[3 * u]     = coords[3 * i];
        pts[3 * u + 1] = coords[3 * i + 1];
        pts[3 * u + 2] = coords[3 * i + 2];
    }

    FILE *f = fopen(out, "w");

    if (!f) {
        fprintf(stderr, "cannot write %s\n", out);
        return 1;
    }

    fprintf(f, "# vtk DataFile Version 3.0\n");
    fprintf(f, "replica of %s\n", in);
    fprintf(f, binary ? "BINARY\n" : "ASCII\n");
    fprintf(f, "DATASET UNSTRUCTURED_GRID\n");

    /* HOPR tensor order -> VTK_HEXAHEDRON cyclic order */
    static const int perm[8] = {0, 1, 3, 2, 4, 5, 7, 6};

    fprintf(f, "POINTS %d double\n", nunique);
    if (binary) {
        for (int u = 0; u < nunique; ++u) {
            put_be64f(f, pts[3*u]);
            put_be64f(f, pts[3*u+1]);
            put_be64f(f, pts[3*u+2]);
        }
        fputc('\n', f);
    } else {
        for (int u = 0; u < nunique; ++u)
            fprintf(f, "%20.10E%20.10E%20.10E\n",
                    pts[3*u], pts[3*u+1], pts[3*u+2]);
    }

    fprintf(f, "CELLS %d %d\n", nelems, nelems * 9);
    if (binary) {
        for (int e = 0; e < nelems; ++e) {
            put_be32(f, 8);
            for (int k = 0; k < 8; ++k)
                put_be32(f, gid[8 * e + perm[k]] - 1);      /* VTK is 0-based */
        }
        fputc('\n', f);
    } else {
        for (int e = 0; e < nelems; ++e) {
            fprintf(f, "%10d", 8);
            for (int k = 0; k < 8; ++k)
                fprintf(f, "%10d", gid[8 * e + perm[k]] - 1);
            fputc('\n', f);
        }
    }

    fprintf(f, "CELL_TYPES %d\n", nelems);
    if (binary) {
        for (int e = 0; e < nelems; ++e)
            put_be32(f, 12);
        fputc('\n', f);
    } else {
        for (int e = 0; e < nelems; ++e)
            fprintf(f, "12\n");
    }

    fclose(f);
    free(pts);
    free(gid);
    free(coords);

    printf("replica: %d elements, %d unique points -> %s\n", nelems, nunique, out);
    return 0;
}
