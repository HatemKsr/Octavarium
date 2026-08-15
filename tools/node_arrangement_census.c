/* ---------------------------------------------------------------------------
 * node_arrangement_census
 *
 * Census of the GlobalNodeIDs numbering and the mortar arrangement of a
 * HOPR-style HDF5 mesh.
 *
 * Standalone mini-tool, NOT part of the build system (same family as
 * replica / mortar_audit / flip_audit / side_census).
 *
 *   compile :  h5cc -O2 -o node_arrangement_census node_arrangement_census.c
 *   run     :  ./node_arrangement_census mesh.h5
 *
 * Part 1, GlobalNodeIDs invariants (the reader may rebuild unique nodes
 * with a sequential counter, same trap as the side IDs):
 *   - first-occurrence monotonicity breaks
 *   - range vs nUniqueNodes attribute
 *   - coordinate consistency: every pair of occurrences of the same ID
 *     carries identical coordinates (checked exactly)
 * Part 2, mortar arrangement per element (what the solver's mortar
 * machinery may or may not support):
 *   - histogram of master faces per element and slave faces per element
 *   - elements that are BOTH master and slave
 *   - master elements that also touch a domain boundary (col5 != 0)
 *   - slave elements that also touch a domain boundary
 * ------------------------------------------------------------------------- */
#include <hdf5.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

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

static int read_int_attr(hid_t f, const char *n)
{
    int v = 0;
    hid_t a = H5Aopen(f, n, H5P_DEFAULT);

    if (a < 0) return -1;
    H5Aread(a, H5T_NATIVE_INT, &v);
    H5Aclose(a);
    return v;
}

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
    const hsize_t nsides = dataset_rows(file, "SideInfo");
    const hsize_t nnodes = dataset_rows(file, "GlobalNodeIDs");
    const int attr_un = read_int_attr(file, "nUniqueNodes");
    int    *ei  = malloc(nelems * 6 * sizeof *ei);
    int    *si  = malloc(nsides * 5 * sizeof *si);
    int    *gid = malloc(nnodes * sizeof *gid);
    double *xyz = malloc(nnodes * 3 * sizeof *xyz);

    if (!ei || !si || !gid || !xyz) {
        fprintf(stderr, "oom\n");
        return 1;
    }
    read_dataset(file, "ElemInfo",      H5T_NATIVE_INT,    ei);
    read_dataset(file, "SideInfo",      H5T_NATIVE_INT,    si);
    read_dataset(file, "GlobalNodeIDs", H5T_NATIVE_INT,    gid);
    read_dataset(file, "NodeCoords",    H5T_NATIVE_DOUBLE, xyz);
    H5Fclose(file);

    printf("%s : %llu elems, %llu node entries, nUniqueNodes attr %d\n",
           argv[1], (unsigned long long)nelems, (unsigned long long)nnodes,
           attr_un);

    /* ---- part 1: node numbering --------------------------------------- */
    long long maxid = 0;

    for (hsize_t i = 0; i < nnodes; ++i)
        if (gid[i] > maxid) maxid = gid[i];
    double *ref = malloc((size_t)(maxid + 1) * 3 * sizeof *ref);
    char   *seen = calloc((size_t)maxid + 1, 1);
    long long mono_bad = 0, next_new = 1, distinct = 0, coord_bad = 0;
    long long firstbreak = -1;

    for (hsize_t i = 0; i < nnodes; ++i) {
        const int a = gid[i];

        if (a <= 0) {
            ++coord_bad;
            continue;
        }
        if (!seen[a]) {
            seen[a] = 1;
            ++distinct;
            memcpy(&ref[3*(size_t)a], &xyz[3*i], 3 * sizeof(double));
            if (a != next_new) {
                ++mono_bad;
                if (firstbreak < 0) firstbreak = (long long)i;
                if (a >= next_new) next_new = a + 1;
            } else ++next_new;
        } else {
            if (ref[3*(size_t)a]   != xyz[3*i] ||
                ref[3*(size_t)a+1] != xyz[3*i+1] ||
                ref[3*(size_t)a+2] != xyz[3*i+2]) ++coord_bad;
        }
    }
    printf("  nodes: distinct %lld (attr %d, max %lld)  first-occurrence "
           "breaks %lld (first at entry %lld)  coord mismatches %lld\n",
           distinct, attr_un, maxid, mono_bad, firstbreak, coord_bad);

    /* ---- part 2: mortar arrangement per element ------------------------ */
    long long hist_m[8] = {0}, hist_s[8] = {0};

    long long both_ms = 0, master_bc = 0, slave_bc = 0, masters = 0,
              slaves = 0;
    for (hsize_t e = 0; e < nelems; ++e) {
        const int oS = ei[6*e + 2], lS = ei[6*e + 3];
        int nm = 0, ns = 0, nbc = 0;

        for (int s = oS; s < lS; ++s) {
            const int *r = &si[5*(hsize_t)s];

            if (r[0] == 104) continue;
            if (r[0] == -104) ++ns;
            else if (r[2] == -1) ++nm;
            if (r[4] != 0) ++nbc;
        }
        ++hist_m[nm > 7 ? 7 : nm];
        ++hist_s[ns > 7 ? 7 : ns];
        if (nm) ++masters;
        if (ns) ++slaves;
        if (nm && ns) ++both_ms;
        if (nm && nbc) ++master_bc;
        if (ns && nbc) ++slave_bc;
    }
    printf("  master faces/elem histogram (0..6):");
    for (int k = 0; k <= 6; ++k) printf(" %lld", hist_m[k]);
    printf("\n  slave  faces/elem histogram (0..6):");
    for (int k = 0; k <= 6; ++k) printf(" %lld", hist_s[k]);
    printf("\n  elems master&slave simultaneously : %lld\n", both_ms);
    printf("  master elems touching a BC face    : %lld  (of %lld masters)\n",
           master_bc, masters);
    printf("  slave  elems touching a BC face    : %lld  (of %lld slaves)\n",
           slave_bc, slaves);

    free(ei);
    free(si);
    free(gid);
    free(xyz);
    free(ref);
    free(seen);
    return 0;
}
