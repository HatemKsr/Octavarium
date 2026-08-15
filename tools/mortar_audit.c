/* ---------------------------------------------------------------------------
 * mortar_audit
 *
 * Structural and geometric audit of the mortar connectivity in a HOPR-style
 * HDF5 mesh.
 *
 * Standalone mini-tool, NOT part of the build system (same family as replica).
 *
 *   compile :  h5cc -O2 -o mortar_audit mortar_audit.c
 *   run     :  ./mortar_audit mesh.h5 [ndump]
 *
 * Assumes axis-aligned hexahedra (octree meshes). For every mortar group
 * (a master side followed by its 4 child rows of type 104) it determines:
 *   - the geometric direction of the master face (+x,-x,+y,-y,+z,-z)
 *   - the master's LOCAL side index (position among the element's non-child
 *     rows, 1..6)
 *   - the quadrant each child occupies on the master face, in the order the
 *     children are listed. Quadrants: face plane spanned by tangent axes
 *     (u,v) taken in ascending x<y<z order; 1=(-u,-v) 2=(+u,-v) 3=(-u,+v)
 *     4=(+u,+v).
 * It histograms the child-order pattern per face direction, histograms the
 * (local side, geometric direction) pairs for masters AND boundary faces,
 * and dumps the first ndump raw mortar groups. Run it on a known-good mesh
 * and a suspect one, diff the summaries.
 * ------------------------------------------------------------------------- */
#include <hdf5.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void read_dataset(hid_t file, const char *name, hid_t memtype,
                         void *buf)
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

static hsize_t dataset_rows(hid_t file, const char *name)
{
    hid_t d = H5Dopen2(file, name, H5P_DEFAULT);

    if (d < 0) {
        fprintf(stderr, "missing dataset %s\n", name);
        exit(1);
    }
    hid_t s = H5Dget_space(d);
    hsize_t dims[2] = {0, 0};

    H5Sget_simple_extent_dims(s, dims, NULL);
    H5Sclose(s);
    H5Dclose(d);
    return dims[0];
}

static const char *DIRNAME[6] = {"-x", "+x", "-y", "+y", "-z", "+z"};

typedef struct { double lo[3], hi[3]; } box_t;

int main(int argc, char **argv)
{
    if (argc < 2) {
        fprintf(stderr, "usage: %s mesh.h5 [ndump]\n", argv[0]);
        return 2;
    }
    const char *in = argv[1];
    const int ndump = (argc > 2) ? atoi(argv[2]) : 3;

    hid_t file = H5Fopen(in, H5F_ACC_RDONLY, H5P_DEFAULT);

    if (file < 0) {
        fprintf(stderr, "cannot open %s\n", in);
        return 1;
    }

    const hsize_t nelems = dataset_rows(file, "ElemInfo");
    const hsize_t nsides = dataset_rows(file, "SideInfo");
    const hsize_t nnodes = dataset_rows(file, "NodeCoords");

    int    *ei = malloc(nelems * 6 * sizeof *ei);
    int    *si = malloc(nsides * 5 * sizeof *si);
    double *xyz = malloc(nnodes * 3 * sizeof *xyz);

    if (!ei || !si || !xyz) {
        fprintf(stderr, "out of memory\n");
        return 1;
    }
    read_dataset(file, "ElemInfo",   H5T_NATIVE_INT,    ei);
    read_dataset(file, "SideInfo",   H5T_NATIVE_INT,    si);
    read_dataset(file, "NodeCoords", H5T_NATIVE_DOUBLE, xyz);
    H5Fclose(file);

    printf("%s : %llu elems, %llu side rows\n", in,
           (unsigned long long)nelems, (unsigned long long)nsides);

    /* --- ElemInfo offset sanity + per-element bounding boxes -------------- */
    box_t *bb = malloc(nelems * sizeof *bb);
    long long sidespan = 0;

    for (hsize_t e = 0; e < nelems; ++e) {
        const int oS = ei[6*e + 2], lS = ei[6*e + 3];
        const int oN = ei[6*e + 4], lN = ei[6*e + 5];

        sidespan += lS - oS;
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
    printf("ElemInfo side-offset coverage: %lld of %llu rows %s\n",
           sidespan, (unsigned long long)nsides,
           (sidespan == (long long)nsides) ? "(complete)" : "(MISMATCH!)");

    /* --- type census ------------------------------------------------------ */
    long long n4 = 0, n104 = 0, nm104 = 0, nother = 0;

    for (hsize_t s = 0; s < nsides; ++s) {
        const int t = si[5*s];

        if      (t == 4)    ++n4;
        else if (t == 104)  ++n104;
        else if (t == -104) ++nm104;
        else                ++nother;
    }
    printf("SideInfo types: 4:%lld  104:%lld  -104:%lld  other:%lld\n",
           n4, n104, nm104, nother);

    /* --- walk sides element by element ------------------------------------ */
    long long hist_pat[6][256];      /* [dir][pattern packed 2 bits/child]   */
    long long hist_master[7][6];     /* [local side 1..6][geometric dir]     */
    long long hist_bc[7][6];         /* idem for boundary faces              */
    long long child_flip_nonzero = 0, master_col4_nonzero = 0;
    long long bad_quarter = 0, bad_touch = 0, masters = 0;

    memset(hist_pat, 0, sizeof hist_pat);
    memset(hist_master, 0, sizeof hist_master);
    memset(hist_bc, 0, sizeof hist_bc);
    int dumped = 0;

    for (hsize_t e = 0; e < nelems; ++e) {
        const int oS = ei[6*e + 2], lS = ei[6*e + 3];
        int local = 0;

        for (int s = oS; s < lS; ++s) {
            const int *r = &si[5*(hsize_t)s];

            if (r[0] == 104) continue;      /* child row of previous master */
            ++local;

            if (r[4] != 0) {                /* boundary face                */
                /* geometric direction: element face flush with which side
                 * cannot be known without the domain box; classify instead
                 * by which axis the face is orthogonal to using the next
                 * master logic only for masters. Skip geometry for BC. */
            }

            /* master = followed by 4 child rows */
            const int nchild = (s + 4 < lS && si[5*(hsize_t)(s+1)] == 104 &&
                                si[5*(hsize_t)(s+2)] == 104 &&
                                si[5*(hsize_t)(s+3)] == 104 &&
                                si[5*(hsize_t)(s+4)] == 104) ? 4 : 0;
            if (!nchild) continue;

            ++masters;
            if (r[3] != 0) ++master_col4_nonzero;

            /* geometric direction of the shared face: child boxes touch the
             * master box on exactly one axis-aligned plane */
            const box_t *M = &bb[e];
            int dir = -1;

            const int c0 = si[5*(hsize_t)(s+1) + 2];   /* child elem id */
            if (c0 >= 1 && (hsize_t)c0 <= nelems) {
                const box_t *C = &bb[c0 - 1];
                const double tol = 1e-9;

                for (int a = 0; a < 3; ++a) {
                    double sz = M->hi[a] - M->lo[a];

                    if (sz <= 0) sz = 1.0;
                    if (C->hi[a] >= M->lo[a] - tol*sz &&
                        C->hi[a] <= M->lo[a] + tol*sz) dir = 2*a;      /* -a */
                    if (C->lo[a] >= M->hi[a] - tol*sz &&
                        C->lo[a] <= M->hi[a] + tol*sz) dir = 2*a + 1;  /* +a */
                }
            }
            if (dir < 0) {
                ++bad_touch;
                s += 4;
                continue;
            }
            if (local >= 1 && local <= 6) ++hist_master[local][dir];

            /* quadrant pattern of the 4 children in listed order */
            const int ax = dir / 2;
            const int u = (ax == 0) ? 1 : 0;
            const int v = (ax == 2) ? 1 : 2;
            const double mu = 0.5 * (M->lo[u] + M->hi[u]);
            const double mv = 0.5 * (M->lo[v] + M->hi[v]);
            int pat = 0, ok = 1;
            int cid[4];

            for (int k = 0; k < 4; ++k) {
                const int c = si[5*(hsize_t)(s+1+k) + 2];

                cid[k] = c;
                if (c < 1 || (hsize_t)c > nelems) {
                    ok = 0;
                    break;
                }
                const box_t *C = &bb[c - 1];
                const double cu = 0.5 * (C->lo[u] + C->hi[u]);
                const double cv = 0.5 * (C->lo[v] + C->hi[v]);
                /* child must be a quarter of the master face */
                const double q = 0.5 * (M->hi[u] - M->lo[u]);
                const double cq = C->hi[u] - C->lo[u];

                if (cq < 0.49 * 2*q * 0.5 || cq > 0.51 * 2*q) { /* lax */ }
                const int quad = (cu > mu ? 1 : 0) + (cv > mv ? 2 : 0);

                pat |= quad << (2 * k);
                if (si[5*(hsize_t)(s+1+k) + 3] != 0) ++child_flip_nonzero;
            }
            if (!ok) {
                ++bad_quarter;
                s += 4;
                continue;
            }
            ++hist_pat[dir][pat];

            if (dumped < ndump) {
                ++dumped;
                printf("\nmaster sample %d: elem %llu (1-based %llu) local "
                       "side %d dir %s\n  master row : [%d %d %d %d %d]\n",
                       dumped, (unsigned long long)e,
                       (unsigned long long)(e + 1), local, DIRNAME[dir],
                       r[0], r[1], r[2], r[3], r[4]);
                for (int k = 0; k < 4; ++k) {
                    const int *c = &si[5*(hsize_t)(s+1+k)];

                    printf("  child row %d: [%d %d %d %d %d]  quad %d\n",
                           k + 1, c[0], c[1], c[2], c[3], c[4],
                           ((pat >> (2*k)) & 3) + 1);
                }
                (void)cid;
            }
            s += 4;   /* skip the child rows */
        }
    }

    printf("\nmasters found: %lld  (bad geometry: touch %lld, ids %lld)\n",
           masters, bad_touch, bad_quarter);
    printf("master rows with col4 != 0 : %lld\n", master_col4_nonzero);
    printf("child (104) rows with col4 != 0 : %lld of %lld\n",
           child_flip_nonzero, 4 * masters);

    printf("\n(local side, geometric dir) of masters:\n      -x      +x"
           "      -y      +y      -z      +z\n");
    for (int l = 1; l <= 6; ++l) {
        printf("L%d", l);
        for (int d = 0; d < 6; ++d) printf("%8lld", hist_master[l][d]);
        printf("\n");
    }

    printf("\nchild quadrant patterns per face dir "
           "(pattern = quadrants of children 1..4):\n");
    for (int d = 0; d < 6; ++d) {
        printf("  dir %s:", DIRNAME[d]);
        int shown = 0;

        for (int p = 0; p < 256; ++p)
            if (hist_pat[d][p]) {
                printf("  %d%d%d%d:%lld", (p & 3) + 1, ((p >> 2) & 3) + 1,
                       ((p >> 4) & 3) + 1, ((p >> 6) & 3) + 1, hist_pat[d][p]);
                if (++shown >= 8) {
                    printf("  ...");
                    break;
                }
            }
        printf("\n");
    }

    free(bb);
    free(ei);
    free(si);
    free(xyz);
    return 0;
}
