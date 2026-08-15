/* ---------------------------------------------------------------------------
 * flip_audit
 *
 * Geometric validation of the flip encoding, col4 of SideInfo, in a
 * HOPR-style HDF5 octree mesh.
 *
 * Standalone mini-tool, NOT part of the build system (same family as
 * replica / mortar_audit).
 *
 *   compile :  h5cc -O2 -o flip_audit flip_audit.c
 *   run     :  ./flip_audit mesh.h5 [ndump]
 *
 * For every interior face pairing (conforming type-4 pairs AND mortar slave
 * rows of type -104) it recomputes the geometric relation between the two
 * face frames and compares it with the encoded col4 = 10*nbLocSide + flip:
 *   - nbLocSide check: does col4/10 equal the neighbour's actual local side?
 *   - flip check: geometric flip defined as the position (1..4) of THIS
 *     side's first corner within the neighbour side's corner list (matching
 *     coordinates; for a mortar slave the master corner grid is the slave
 *     quarter, so matching is done on the shared corner only).
 * Face corners follow the HOPR/CGNS side->node maps on the cyclic corner
 * ordering; the file stores tensor order (perm 0,1,3,2,4,5,7,6).
 * Histograms (encoded flip x geometric flip) separately for conforming
 * faces and for mortar slaves. Calibrate on a mesh known to run.
 * ------------------------------------------------------------------------- */
#include <hdf5.h>
#include <math.h>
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

/* tensor-order index (0-based) of cyclic corner c (0-based) */
static const int CYC[8] = {0, 1, 3, 2, 4, 5, 7, 6};
/* HOPR/CGNS side -> cyclic corners (1-based cyclic ids) */
static const int SIDE[6][4] = {
    {1, 4, 3, 2}, {1, 2, 6, 5}, {2, 3, 7, 6},
    {3, 4, 8, 7}, {1, 5, 8, 4}, {5, 6, 7, 8}
};

static const int *EI;      /* ElemInfo  nelems x 6 */
static const int *SI;      /* SideInfo  nsides x 5 */
static const double *XYZ;  /* NodeCoords nnodes x 3 */

/* corners (4x3) of local side ls (1..6) of element e (0-based) */
static void face_corners(hsize_t e, int ls, double c[4][3])
{
    const int oN = EI[6*e + 4];

    for (int k = 0; k < 4; ++k) {
        const int cyc = SIDE[ls-1][k] - 1;
        const int n = oN + CYC[cyc];

        for (int a = 0; a < 3; ++a) c[k][a] = XYZ[3*(hsize_t)n + a];
    }
}

static int same_pt(const double *p, const double *q, double tol)
{
    return fabs(p[0]-q[0]) < tol && fabs(p[1]-q[1]) < tol &&
           fabs(p[2]-q[2]) < tol;
}

int main(int argc, char **argv)
{
    if (argc < 2) {
        fprintf(stderr, "usage: %s mesh.h5 [ndump]\n", argv[0]);
        return 2;
    }
    const char *in = argv[1];
    const int ndump = (argc > 2) ? atoi(argv[2]) : 4;

    hid_t file = H5Fopen(in, H5F_ACC_RDONLY, H5P_DEFAULT);

    if (file < 0) {
        fprintf(stderr, "cannot open %s\n", in);
        return 1;
    }
    const hsize_t nelems = dataset_rows(file, "ElemInfo");
    const hsize_t nsides = dataset_rows(file, "SideInfo");
    const hsize_t nnodes = dataset_rows(file, "NodeCoords");
    int    *ei  = malloc(nelems * 6 * sizeof *ei);
    int    *si  = malloc(nsides * 5 * sizeof *si);
    double *xyz = malloc(nnodes * 3 * sizeof *xyz);

    if (!ei || !si || !xyz) {
        fprintf(stderr, "out of memory\n");
        return 1;
    }
    read_dataset(file, "ElemInfo",   H5T_NATIVE_INT,    ei);
    read_dataset(file, "SideInfo",   H5T_NATIVE_INT,    si);
    read_dataset(file, "NodeCoords", H5T_NATIVE_DOUBLE, xyz);
    H5Fclose(file);
    EI = ei;
    SI = si;
    XYZ = xyz;

    /* row -> owning element and local side (0 while inside child rows) */
    int *row_elem = malloc(nsides * sizeof *row_elem);   /* 1-based elem  */
    int *row_loc  = malloc(nsides * sizeof *row_loc);    /* 1..6, 0=child */
    int *loc_row  = malloc(nelems * 6 * sizeof *loc_row);/* elem,loc->row */
    if (!row_elem || !row_loc || !loc_row) {
        fprintf(stderr, "out of memory\n");
        return 1;
    }
    for (hsize_t e = 0; e < nelems; ++e) {
        const int oS = ei[6*e + 2], lS = ei[6*e + 3];
        int local = 0;

        for (int s = oS; s < lS; ++s) {
            row_elem[s] = (int)e + 1;
            if (si[5*(hsize_t)s] == 104) {
                row_loc[s] = 0;
                continue;
            }
            ++local;
            row_loc[s] = local;
            if (local <= 6) loc_row[6*e + local - 1] = s;
        }
        if (local != 6)
            fprintf(stderr, "elem %llu has %d local sides!\n",
                    (unsigned long long)(e+1), local);
    }

    /* element size (for tolerances) from first element */
    double tol = 1e-6;

    long long hist_conf[6][6];   /* [encoded flip 0..5][geom flip 0..5] */
    long long hist_mort[6][6];
    long long conf_locbad = 0, mort_badflip = 0, conf_n = 0, mort_n = 0;
    long long mort_nbbad = 0, geom_fail = 0;

    memset(hist_conf, 0, sizeof hist_conf);
    memset(hist_mort, 0, sizeof hist_mort);
    int dumped = 0;

    for (hsize_t s = 0; s < nsides; ++s) {
        const int *r = &si[5*s];
        const int type = r[0];

        if (type == 104 || r[4] != 0) continue;        /* child row or BC  */
        const int nbelem = r[2];

        if (nbelem == -1 || nbelem == 0) continue;     /* master or bndry  */
        if (r[3] == 0) continue;                       /* no flip encoded  */

        const int e   = row_elem[s];                   /* 1-based          */
        const int ls  = row_loc[s];
        const int is_mortar = (type == -104);
        /* The 10*nbLocSide + flip packing applies to type-4 rows only. On a
         * mortar slave row HOPR stores the flip ALONE (verified: a FLEXI
         * reference mesh holds 1 or 2 there, never a two-digit code), the
         * master is already named in col 3 and the mortar group gives its
         * local side. Decoding /10 there yields 0 and used to be reported as
         * a mismatch on every slave row, including HOPR's own meshes. */
        const int enc_loc  = is_mortar ? -1     : r[3] / 10;
        const int enc_flip = is_mortar ? r[3]   : r[3] % 10;

        /* neighbour local side: for conforming faces trust enc_loc to pick
         * the face, then verify geometrically; find it by scanning the
         * neighbour's 6 sides for the one whose corner set contains this
         * side's first corner and (conforming) all 4 corners. */
        double mine[4][3];

        face_corners((hsize_t)(e-1), ls, mine);

        int nb_ls = -1;
        double nbf[4][3];
        int found4 = 0;

        for (int t = 1; t <= 6 && nb_ls < 0; ++t) {
            double cand[4][3];

            face_corners((hsize_t)(nbelem-1), t, cand);
            int match = 0;

            for (int k = 0; k < 4; ++k)
                for (int m = 0; m < 4; ++m)
                    if (same_pt(mine[k], cand[m], tol)) {
                        ++match;
                        break;
                    }
            const int need = is_mortar ? 1 : 4;   /* slave shares >=1 corner
                                                     + face containment     */
            if (match >= need) {
                if (is_mortar) {
                    /* slave quarter must lie inside master face plane box */
                    double lo[3], hi[3];

                    for (int a = 0; a < 3; ++a) {
                        lo[a]=1e300;
                        hi[a]=-1e300;
                    }
                    for (int m = 0; m < 4; ++m)
                        for (int a = 0; a < 3; ++a) {
                            if (cand[m][a] < lo[a]) lo[a] = cand[m][a];
                            if (cand[m][a] > hi[a]) hi[a] = cand[m][a];
                        }
                    int inside = 1;

                    for (int k = 0; k < 4; ++k)
                        for (int a = 0; a < 3; ++a)
                            if (mine[k][a] < lo[a]-tol || mine[k][a] > hi[a]+tol)
                                inside = 0;
                    if (!inside) continue;
                }
                nb_ls = t;
                found4 = match;
                memcpy(nbf, cand, sizeof cand);
            }
        }
        (void)found4;
        if (nb_ls < 0) {
            ++geom_fail;
            continue;
        }

        /* geometric flip: position (1..4) of MY first corner in the
         * neighbour side's corner list. Conforming: exact corner match.
         * Mortar slave: my quarter's corners include exactly one corner of
         * the master face; flip is derived from the shared corner: position
         * of the shared corner in my list vs in the master's list. HORSES
         * convention to be read off the calibration histogram. */
        int geo = 0;

        if (!is_mortar) {
            for (int m = 0; m < 4; ++m)
                if (same_pt(mine[0], nbf[m], tol)) geo = m + 1;
        } else {
            /* find shared corner */
            int km = -1, mm = -1;

            for (int k = 0; k < 4 && km < 0; ++k)
                for (int m = 0; m < 4; ++m)
                    if (same_pt(mine[k], nbf[m], tol)) {
                        km = k;
                        mm = m;
                        break;
                    }
            if (km < 0) {
                ++geom_fail;
                continue;
            }
            /* rotation that brings my corner km onto master corner mm:
             * candidate flip = position of my corner 1 on the master face
             * grid = (mm - km) mod 4 + 1 (both lists are CCW around the
             * SAME outward... opposite normals -> reversed; report raw) */
            geo = ((mm - km) % 4 + 4) % 4 + 1;
        }

        if (is_mortar) {
            ++mort_n;
            /* no nbLocSide is encoded on a slave row, so there is nothing to
             * cross-check here; what must hold is that col4 is a bare flip */
            if (r[3] < 1 || r[3] > 4) ++mort_badflip;
            /* nbelem cross-check: master's child row pointing back */
            if (enc_flip >= 0 && enc_flip < 6 && geo >= 0 && geo < 6)
                ++hist_mort[enc_flip][geo];
            if (dumped < ndump) {
                ++dumped;
                printf("mortar slave sample %d: elem %d loc %d -> master "
                       "elem %d (its loc %d, encoded loc %d) enc_flip %d "
                       "geo %d  row [%d %d %d %d %d]\n",
                       dumped, e, ls, nbelem, nb_ls, enc_loc, enc_flip, geo,
                       r[0], r[1], r[2], r[3], r[4]);
            }
        } else {
            ++conf_n;
            if (nb_ls != enc_loc) ++conf_locbad;
            if (enc_flip >= 0 && enc_flip < 6 && geo >= 0 && geo < 6)
                ++hist_conf[enc_flip][geo];
        }
        (void)mort_nbbad;
    }

    printf("\n%s\n", in);
    printf("conforming interior half-faces checked : %lld  (nbLocSide "
           "mismatches: %lld, geometry failures: %lld)\n",
           conf_n, conf_locbad, geom_fail);
    printf("encoded flip x geometric flip (conforming):\n        geo0    "
           "geo1    geo2    geo3    geo4\n");
    for (int i = 0; i < 6; ++i) {
        long long tot = 0;

        for (int j = 0; j < 6; ++j) tot += hist_conf[i][j];
        if (!tot) continue;
        printf("enc%d", i);
        for (int j = 0; j < 5; ++j) printf("%8lld", hist_conf[i][j]);
        printf("\n");
    }
    printf("\nmortar slave rows checked : %lld  (col4 outside the bare-flip "
           "range 1..4: %lld)\n", mort_n, mort_badflip);
    printf("encoded flip x geometric flip (mortar slaves):\n        geo0"
           "    geo1    geo2    geo3    geo4\n");
    for (int i = 0; i < 6; ++i) {
        long long tot = 0;

        for (int j = 0; j < 6; ++j) tot += hist_mort[i][j];
        if (!tot) continue;
        printf("enc%d", i);
        for (int j = 0; j < 5; ++j) printf("%8lld", hist_mort[i][j]);
        printf("\n");
    }

    free(ei);
    free(si);
    free(xyz);
    free(row_elem);
    free(row_loc);
    free(loc_row);
    return 0;
}
