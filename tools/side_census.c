/* ---------------------------------------------------------------------------
 * side_census
 *
 * GlobalSideID invariants of a HOPR-style HDF5 mesh.
 * Standalone mini-tool, NOT part of the build system (same family as
 * replica / mortar_audit / flip_audit).
 *
 *   compile :  h5cc -O2 -o side_census side_census.c
 *   run     :  ./side_census mesh.h5 [ndump]
 *
 * Reads SideInfo and reports every invariant a mesh reader might rely on:
 *   - sign census of col2 per row type (4 interior/BC, 4 master, 104, -104)
 *   - multiplicity of |GlobalSideID| (1x boundary+master, 2x paired, other)
 *   - distinct-ID count and max |ID| vs the nUniqueSides attribute
 *   - sign pattern within each 2x pair in file order (+/-, +/+...)
 *   - first-occurrence monotonicity: scanning rows top to bottom, is every
 *     new |ID| == (previous new |ID|)+1 ? (HOPR numbers sides by first
 *     occurrence; a sequential-counter reader dies if this fails)
 *   - mortar groups: children IDs consecutive to the master's ID (S+1..S+4)?
 * Dumps the first ndump violations of monotonicity with row context.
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
        fprintf(stderr, "usage: %s mesh.h5 [ndump]\n", argv[0]);
        return 2;
    }
    const int ndump = (argc > 2) ? atoi(argv[2]) : 5;
    hid_t file = H5Fopen(argv[1], H5F_ACC_RDONLY, H5P_DEFAULT);

    if (file < 0) {
        fprintf(stderr, "cannot open %s\n", argv[1]);
        return 1;
    }
    const hsize_t nsides = dataset_rows(file, "SideInfo");
    const int attr_us = read_int_attr(file, "nUniqueSides");
    int *si = malloc(nsides * 5 * sizeof *si);

    if (!si) {
        fprintf(stderr, "out of memory\n");
        return 1;
    }
    read_dataset(file, "SideInfo", H5T_NATIVE_INT, si);
    H5Fclose(file);

    printf("%s : %llu side rows, nUniqueSides attr = %d\n",
           argv[1], (unsigned long long)nsides, attr_us);

    /* sign census per class */
    long long pos[4] = {0}, neg[4] = {0}, zero[4] = {0};

    const char *CLS[4] = {"type4 int/BC", "type4 master", "104 child",
                          "-104 slave"};
    long long maxid = 0;

    for (hsize_t s = 0; s < nsides; ++s) {
        const int *r = &si[5*s];
        int cls = 0;

        if      (r[0] == 104)  cls = 2;
        else if (r[0] == -104) cls = 3;
        else if (r[2] == -1)   cls = 1;
        const long long id = r[1];

        if (id > 0) ++pos[cls];
        else if (id < 0) ++neg[cls];
        else ++zero[cls];
        if (llabs(id) > maxid) maxid = llabs(id);
    }
    for (int c = 0; c < 4; ++c)
        printf("  %-13s : +%lld  -%lld  0:%lld\n",
               CLS[c], pos[c], neg[c], zero[c]);
    printf("  max |GlobalSideID| = %lld\n", maxid);

    /* multiplicity + pair sign pattern + first-occurrence monotonicity */
    int *mult = calloc((size_t)maxid + 1, sizeof *mult);
    int *first_sign = calloc((size_t)maxid + 1, sizeof *first_sign);

    long long pp = 0, pn = 0, np = 0, nn = 0;   /* pair sign patterns */
    long long next_new = 1, mono_bad = 0, distinct = 0;
    int dumped = 0;

    for (hsize_t s = 0; s < nsides; ++s) {
        const long long id = si[5*s + 1];

        if (id == 0) continue;
        const long long a = llabs(id);

        if (mult[a] == 0) {
            ++distinct;
            first_sign[a] = (id > 0) ? 1 : -1;
            if (a != next_new) {
                ++mono_bad;
                if (dumped < ndump) {
                    ++dumped;
                    printf("  monotonicity break %d at row %llu: new id %lld"
                           " (expected %lld)  row [%d %d %d %d %d]\n",
                           dumped, (unsigned long long)s, a, next_new,
                           si[5*s], si[5*s+1], si[5*s+2], si[5*s+3],
                           si[5*s+4]);
                }
                if (a >= next_new) next_new = a + 1;
            } else {
                ++next_new;
            }
        } else if (mult[a] == 1) {
            const int s2 = (id > 0) ? 1 : -1;

            if (first_sign[a] > 0 && s2 > 0) ++pp;
            if (first_sign[a] > 0 && s2 < 0) ++pn;
            if (first_sign[a] < 0 && s2 > 0) ++np;
            if (first_sign[a] < 0 && s2 < 0) ++nn;
        }
        ++mult[a];
    }
    long long m1 = 0, m2 = 0, mx = 0;

    for (long long a = 1; a <= maxid; ++a) {
        if      (mult[a] == 1) ++m1;
        else if (mult[a] == 2) ++m2;
        else if (mult[a] >  2) ++mx;
    }
    printf("  distinct IDs = %lld (attr %d, max %lld)  multiplicity 1x:%lld"
           "  2x:%lld  >2x:%lld\n", distinct, attr_us, maxid, m1, m2, mx);
    printf("  2x pair sign order (first,second): ++:%lld  +-:%lld  -+:%lld"
           "  --:%lld\n", pp, pn, np, nn);
    printf("  first-occurrence monotonicity breaks : %lld\n", mono_bad);

    /* mortar groups: children consecutive to master? */
    long long groups = 0, consec = 0, notconsec = 0;

    for (hsize_t s = 0; s + 4 < nsides; ++s) {
        if (si[5*s] == 104) continue;
        if (si[5*(s+1)] != 104 || si[5*(s+2)] != 104 ||
            si[5*(s+3)] != 104 || si[5*(s+4)] != 104) continue;
        ++groups;
        const int S = si[5*s + 1];
        int ok = 1;

        for (int k = 1; k <= 4; ++k)
            if (si[5*(s+k) + 1] != S + k) ok = 0;
        if (ok) ++consec;
        else ++notconsec;
        s += 4;
    }
    printf("  mortar groups %lld : children==S+1..S+4 in %lld, scattered in"
           " %lld\n", groups, consec, notconsec);

    free(si);
    free(mult);
    free(first_sign);
    return 0;
}
