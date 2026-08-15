/* ---------------------------------------------------------------------------
 * tiling_check
 *
 * Strict geometric check that the four child faces of every mortar group
 * tile the master face exactly, which is what 2:1 balance requires.
 *
 * Standalone mini-tool, NOT part of the build system (same family as
 * replica / mortar_audit / flip_audit / side_census).
 *
 *   compile :  h5cc -O2 -o tiling_check tiling_check.c
 *   run     :  ./tiling_check mesh.h5 [ndump]
 *
 * For every master group (row with 4 following type-104 rows):
 *   - the shared plane: child boxes flush with one master box plane
 *   - each child face must span EXACTLY half the master face in both
 *     tangent axes (strict half, tolerance 1e-9 relative)
 *   - the 4 children must cover the 4 distinct quadrants
 * Reports the count of violating groups, a histogram of the master/child
 * face-size ratio, and dumps the first ndump violations with coordinates.
 * Any ratio other than exactly 2 means the 2:1 face balance is broken and
 * the 1:4 mortar encoding no longer describes the actual geometry.
 * ------------------------------------------------------------------------- */
#include <hdf5.h>
#include <math.h>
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

typedef struct { double lo[3], hi[3]; } box_t;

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
    const hsize_t nelems = dataset_rows(file, "ElemInfo");
    const hsize_t nsides = dataset_rows(file, "SideInfo");
    const hsize_t nnodes = dataset_rows(file, "NodeCoords");
    int    *ei  = malloc(nelems * 6 * sizeof *ei);
    int    *si  = malloc(nsides * 5 * sizeof *si);
    double *xyz = malloc(nnodes * 3 * sizeof *xyz);

    if (!ei || !si || !xyz) {
        fprintf(stderr, "oom\n");
        return 1;
    }
    read_dataset(file, "ElemInfo",   H5T_NATIVE_INT,    ei);
    read_dataset(file, "SideInfo",   H5T_NATIVE_INT,    si);
    read_dataset(file, "NodeCoords", H5T_NATIVE_DOUBLE, xyz);
    H5Fclose(file);

    box_t *bb = malloc(nelems * sizeof *bb);

    for (hsize_t e = 0; e < nelems; ++e) {
        const int oN = ei[6*e + 4], lN = ei[6*e + 5];
        box_t *b = &bb[e];

        for (int a = 0; a < 3; ++a) {
            b->lo[a] = 1e300;
            b->hi[a] = -1e300;
        }
        for (int n = oN; n < lN; ++n)
            for (int a = 0; a < 3; ++a) {
                const double c = xyz[3*(hsize_t)n + a];

                if (c < b->lo[a]) b->lo[a] = c;
                if (c > b->hi[a]) b->hi[a] = c;
            }
    }

    long long groups = 0, ok_groups = 0, bad_half = 0, bad_quad = 0,
              bad_dir = 0;
    long long ratio_hist[9] = {0};   /* rounded master/child size ratio 0..8 */
    int dumped = 0;

    for (hsize_t e = 0; e < nelems; ++e) {
        const int oS = ei[6*e + 2], lS = ei[6*e + 3];

        for (int s = oS; s < lS; ++s) {
            if (si[5*(hsize_t)s] == 104) continue;
            const int grp = (s + 4 < lS && si[5*(hsize_t)(s+1)] == 104 &&
                             si[5*(hsize_t)(s+2)] == 104 &&
                             si[5*(hsize_t)(s+3)] == 104 &&
                             si[5*(hsize_t)(s+4)] == 104);
            if (!grp) continue;
            ++groups;
            const box_t *M = &bb[e];

            /* face direction from first child */
            int dir = -1;
            const int c0 = si[5*(hsize_t)(s+1) + 2];

            if (c0 >= 1 && (hsize_t)c0 <= nelems) {
                const box_t *C = &bb[c0 - 1];

                for (int a = 0; a < 3; ++a) {
                    const double sz = M->hi[a] - M->lo[a];
                    const double tol = 1e-9 * sz;

                    if (fabs(C->hi[a] - M->lo[a]) < tol) dir = 2*a;
                    if (fabs(C->lo[a] - M->hi[a]) < tol) dir = 2*a + 1;
                }
            }
            if (dir < 0) {
                ++bad_dir;
                s += 4;
                continue;
            }
            const int ax = dir / 2;
            const int u = (ax == 0) ? 1 : 0;
            const int v = (ax == 2) ? 1 : 2;
            const double Mu = M->hi[u] - M->lo[u];
            const double Mv = M->hi[v] - M->lo[v];
            const double tol = 1e-9 * Mu;

            int quads = 0, half_ok = 1, ids_ok = 1;
            double worst_ratio = 2.0;

            for (int k = 1; k <= 4; ++k) {
                const int c = si[5*(hsize_t)(s+k) + 2];

                if (c < 1 || (hsize_t)c > nelems) {
                    ids_ok = 0;
                    break;
                }
                const box_t *C = &bb[c - 1];
                const double Cu = C->hi[u] - C->lo[u];
                const double Cv = C->hi[v] - C->lo[v];
                const double r = Mu / Cu;
                const int ri = (int)floor(r + 0.5);

                ++ratio_hist[(ri < 0) ? 0 : (ri > 8 ? 8 : ri)];
                if (fabs(r - 2.0) > fabs(worst_ratio - 2.0)) worst_ratio = r;
                if (fabs(Cu - 0.5*Mu) > tol || fabs(Cv - 0.5*Mv) > tol)
                    half_ok = 0;
                /* child corner must sit exactly on a master quadrant:
                 * lo/hi in u must equal {M.lo, mid, M.hi} half-points */
                const double mu = 0.5*(M->lo[u] + M->hi[u]);
                const double mv = 0.5*(M->lo[v] + M->hi[v]);
                const int qu = (C->lo[u] > mu - tol);
                const int qv = (C->lo[v] > mv - tol);
                const double eu = qu ? mu : M->lo[u];
                const double ev = qv ? mv : M->lo[v];

                if (fabs(C->lo[u] - eu) > tol || fabs(C->lo[v] - ev) > tol)
                    half_ok = 0;
                quads |= 1 << (qu + 2*qv);
            }
            if (!ids_ok) {
                ++bad_dir;
                s += 4;
                continue;
            }
            if (!half_ok) {
                ++bad_half;
                if (dumped < ndump) {
                    ++dumped;
                    printf("BAD tiling: master elem %llu dir-axis %d  "
                           "master u-size %.6f  worst ratio %.6f\n",
                           (unsigned long long)(e+1), dir, Mu, worst_ratio);
                    printf("  master box x[%.4f,%.4f] y[%.4f,%.4f] "
                           "z[%.4f,%.4f]\n", M->lo[0], M->hi[0], M->lo[1],
                           M->hi[1], M->lo[2], M->hi[2]);
                    for (int k = 1; k <= 4; ++k) {
                        const int c = si[5*(hsize_t)(s+k) + 2];
                        const box_t *C = &bb[c - 1];

                        printf("  child %d elem %d box x[%.4f,%.4f] "
                               "y[%.4f,%.4f] z[%.4f,%.4f]\n", k, c,
                               C->lo[0], C->hi[0], C->lo[1], C->hi[1],
                               C->lo[2], C->hi[2]);
                    }
                }
            } else if (quads != 0xF) {
                ++bad_quad;
            } else {
                ++ok_groups;
            }
            s += 4;
        }
    }

    printf("%s\n", argv[1]);
    printf("  mortar groups %lld : exact 2:1 tiling OK %lld, bad half-size "
           "%lld, bad quadrant cover %lld, unresolved %lld\n",
           groups, ok_groups, bad_half, bad_quad, bad_dir);
    printf("  master/child size-ratio histogram (index=rounded ratio):");
    for (int k = 0; k <= 8; ++k)
        if (ratio_hist[k]) printf("  %d:%lld", k, ratio_hist[k]);
    printf("\n");

    free(ei);
    free(si);
    free(xyz);
    free(bb);
    return 0;
}
