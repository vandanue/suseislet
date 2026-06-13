/*
 * seislet.c  --  Seislet transform (lifting scheme)
 *
 * Ported from Madagascar (Copyright 2004 University of Texas at Austin)
 * to Seismic Unix.
 *
 * STATUS: Ported. CANNOT LINK yet — needs predict.c (which needs pwd.c).
 *
 * CHANGES FROM ORIGINAL  (algorithm code is identical):
 *  #include <rsf.h>              → #include "su.h"  + stdbool + math
 *  sf_floatalloc2(n, nt)         → ealloc2float(n, nt)
 *  sf_floatalloc(n)              → ealloc1float(n)
 *  sf_error("msg", ...)          → err("msg", ...)
 *  sf_adjnull(adj,add,nx,ny,x,y) → adjnull(adj,add,nx,ny,x,y)
 */

#include <math.h>       /* sqrtf                                     */
#include <stdbool.h>    /* bool, true, false                         */

#include "su.h"         /* ealloc1float, ealloc2float, err           */
#include "suutils.h"    /* adjnull (replaces sf_adjnull)             */
#include "seislet.h"
#include "predict.h"

/* ---- module-level state (private) ---- */
static int   nt, n;
static bool  inv, unit;
static float **t, **d, *t1, *t2, *w;
static void (*transform)(bool);


/* ================================================================== */
/*  Internal helpers: predict forward/backward along trace direction  */
/* ================================================================== */

static void predict_forw(bool adj, float *tt, int i, int j)
{
    int i2;
    for (i2 = i; i2 < i + j; i2++) {
        predict_step(adj, true, tt, d[i2]);
    }
}

static void predict_back(bool adj, float *tt, int i, int j)
{
    int i2;
    for (i2 = i + j - 1; i2 >= i; i2--) {
        predict_step(adj, false, tt, d[i2]);
    }
}


/* ================================================================== */
/*  Lifting-scheme transforms (Haar / linear / biorthogonal)          */
/*  These are pure algorithm — identical to Madagascar original        */
/* ================================================================== */

static void haar(bool adj)
{
    int i, j, i1;

    if (adj) {
        for (j = 1; j <= nt / 2; j *= 2) {
            for (i = 0; i < nt - j; i += 2 * j) {
                if (inv) {
                    for (i1 = 0; i1 < n; i1++) t1[i1] = t[i][i1];
                    predict_forw(false, t1, i, j);
                    for (i1 = 0; i1 < n; i1++) t[i+j][i1] -= t1[i1];
                    for (i1 = 0; i1 < n; i1++) t2[i1] = t[i+j][i1];
                    predict_back(false, t2, i, j);
                    for (i1 = 0; i1 < n; i1++) t[i][i1] += t2[i1] / 2;
                } else {
                    for (i1 = 0; i1 < n; i1++) t1[i1] = t[i+j][i1];
                    predict_back(false, t1, i, j);
                    for (i1 = 0; i1 < n; i1++) t[i][i1] += t1[i1];
                    for (i1 = 0; i1 < n; i1++) t2[i1] = t[i][i1];
                    predict_forw(false, t2, i, j);
                    for (i1 = 0; i1 < n; i1++) t[i+j][i1] -= t2[i1] / 2;
                }
            }
        }
    } else {
        for (j = nt / 2; j >= 1; j /= 2) {
            for (i = 0; i < nt - j; i += 2 * j) {
                for (i1 = 0; i1 < n; i1++) t2[i1] = t[i+j][i1];
                predict_back(false, t2, i, j);
                for (i1 = 0; i1 < n; i1++) t[i][i1] -= t2[i1] / 2;
                for (i1 = 0; i1 < n; i1++) t1[i1] = t[i][i1];
                predict_forw(false, t1, i, j);
                for (i1 = 0; i1 < n; i1++) t[i+j][i1] += t1[i1];
            }
        }
    }
}


static void linear(bool adj)
{
    int i, j, i1;

    if (adj) {
        for (j = 1; j <= nt / 2; j *= 2) {
            if (inv) {
                for (i = 0; i < nt - 2*j; i += 2*j) {
                    for (i1 = 0; i1 < n; i1++) {
                        t1[i1] = t[i][i1];
                        t2[i1] = t[i+2*j][i1];
                    }
                    predict_forw(false, t1, i, j);
                    predict_back(false, t2, i+j, j);
                    for (i1 = 0; i1 < n; i1++) t[i+j][i1] -= (t1[i1]+t2[i1])/2;
                }
                if (i + j < nt) {
                    for (i1 = 0; i1 < n; i1++) t1[i1] = t[i][i1];
                    predict_forw(false, t1, i, j);
                    for (i1 = 0; i1 < n; i1++) t[i+j][i1] -= t1[i1];
                }
                for (i1 = 0; i1 < n; i1++) t1[i1] = t[j][i1];
                predict_back(false, t1, 0, j);
                for (i1 = 0; i1 < n; i1++) t[0][i1] += t1[i1] / 2;
                for (i = 2*j; i < nt - j; i += 2*j) {
                    for (i1 = 0; i1 < n; i1++) {
                        t1[i1] = t[i+j][i1];
                        t2[i1] = t[i-j][i1];
                    }
                    predict_back(false, t1, i, j);
                    predict_forw(false, t2, i-j, j);
                    for (i1 = 0; i1 < n; i1++) t[i][i1] += (t1[i1]+t2[i1])/4;
                }
            } else {
                for (i = 0; i < nt - 2*j; i += 2*j) {
                    for (i1 = 0; i1 < n; i1++) {
                        t1[i1] = t[i+j][i1];
                        t2[i1] = t[i+j][i1];
                    }
                    predict_back(false, t1, i, j);
                    predict_forw(false, t2, i+j, j);
                    for (i1 = 0; i1 < n; i1++) {
                        t[i][i1]     += t1[i1] / 2;
                        t[i+2*j][i1] += t2[i1] / 2;
                    }
                }
                if (i + j < nt) {
                    for (i1 = 0; i1 < n; i1++) t1[i1] = t[i+j][i1];
                    predict_back(false, t1, i, j);
                    for (i1 = 0; i1 < n; i1++) t[i][i1] += t1[i1];
                }
                for (i1 = 0; i1 < n; i1++) t1[i1] = t[0][i1];
                predict_forw(false, t1, 0, j);
                for (i1 = 0; i1 < n; i1++) t[j][i1] -= t1[i1] / 2;
                for (i = 2*j; i < nt - j; i += 2*j) {
                    for (i1 = 0; i1 < n; i1++) {
                        t1[i1] = t[i][i1];
                        t2[i1] = t[i][i1];
                    }
                    predict_forw(false, t1, i, j);
                    predict_back(false, t2, i-j, j);
                    for (i1 = 0; i1 < n; i1++) {
                        t[i+j][i1] -= t1[i1] / 4;
                        t[i-j][i1] -= t2[i1] / 4;
                    }
                }
            }
        }
    } else {
        for (j = nt / 2; j >= 1; j /= 2) {
            for (i = 2*j; i < nt - j; i += 2*j) {
                for (i1 = 0; i1 < n; i1++) {
                    t1[i1] = t[i+j][i1];
                    t2[i1] = t[i-j][i1];
                }
                predict_back(false, t1, i, j);
                predict_forw(false, t2, i-j, j);
                for (i1 = 0; i1 < n; i1++) t[i][i1] -= (t1[i1]+t2[i1])/4;
            }
            for (i1 = 0; i1 < n; i1++) t1[i1] = t[j][i1];
            predict_back(false, t1, 0, j);
            for (i1 = 0; i1 < n; i1++) t[0][i1] -= t1[i1] / 2;
            for (i = 0; i < nt - 2*j; i += 2*j) {
                for (i1 = 0; i1 < n; i1++) {
                    t1[i1] = t[i][i1];
                    t2[i1] = t[i+2*j][i1];
                }
                predict_forw(false, t1, i, j);
                predict_back(false, t2, i+j, j);
                for (i1 = 0; i1 < n; i1++) t[i+j][i1] += (t1[i1]+t2[i1])/2;
            }
            if (i + j < nt) {
                for (i1 = 0; i1 < n; i1++) t1[i1] = t[i][i1];
                predict_forw(false, t1, i, j);
                for (i1 = 0; i1 < n; i1++) t[i+j][i1] += t1[i1];
            }
        }
    }
}


static void biorthogonal(bool adj)
{
    int   i, j, i1;
    float a;

    if (adj) {
        for (j = 1; j <= nt / 2; j *= 2) {
            if (inv) {
                /* Step 1 undo */
                a = -1.586134342f;
                for (i = 0; i < nt - 2*j; i += 2*j) {
                    for (i1 = 0; i1 < n; i1++) {
                        t1[i1] = t[i][i1];
                        t2[i1] = t[i+2*j][i1];
                    }
                    predict_forw(false, t1, i, j);
                    predict_back(false, t2, i+j, j);
                    for (i1 = 0; i1 < n; i1++) t[i+j][i1] += (t1[i1]+t2[i1])*a;
                }
                if (i + j < nt) {
                    for (i1 = 0; i1 < n; i1++) t1[i1] = t[i][i1];
                    predict_forw(false, t1, i, j);
                    for (i1 = 0; i1 < n; i1++) t[i+j][i1] += 2*a*t1[i1];
                }
                a = -0.05298011854f;
                for (i1 = 0; i1 < n; i1++) t1[i1] = t[j][i1];
                predict_back(false, t1, 0, j);
                for (i1 = 0; i1 < n; i1++) t[0][i1] += 2*a*t1[i1];
                for (i = 2*j; i < nt - j; i += 2*j) {
                    for (i1 = 0; i1 < n; i1++) {
                        t1[i1] = t[i+j][i1];
                        t2[i1] = t[i-j][i1];
                    }
                    predict_back(false, t1, i, j);
                    predict_forw(false, t2, i-j, j);
                    for (i1 = 0; i1 < n; i1++) t[i][i1] += (t1[i1]+t2[i1])*a;
                }

                /* Step 2 undo */
                a = 0.8829110762f;
                for (i = 0; i < nt - 2*j; i += 2*j) {
                    for (i1 = 0; i1 < n; i1++) {
                        t1[i1] = t[i][i1];
                        t2[i1] = t[i+2*j][i1];
                    }
                    predict_forw(false, t1, i, j);
                    predict_back(false, t2, i+j, j);
                    for (i1 = 0; i1 < n; i1++) t[i+j][i1] += (t1[i1]+t2[i1])*a;
                }
                if (i + j < nt) {
                    for (i1 = 0; i1 < n; i1++) t1[i1] = t[i][i1];
                    predict_forw(false, t1, i, j);
                    for (i1 = 0; i1 < n; i1++) t[i+j][i1] += 2*a*t1[i1];
                }
                a = 0.4435068522f;
                for (i1 = 0; i1 < n; i1++) t1[i1] = t[j][i1];
                predict_back(false, t1, 0, j);
                for (i1 = 0; i1 < n; i1++) t[0][i1] += 2*a*t1[i1];
                for (i = 2*j; i < nt - j; i += 2*j) {
                    for (i1 = 0; i1 < n; i1++) {
                        t1[i1] = t[i+j][i1];
                        t2[i1] = t[i-j][i1];
                    }
                    predict_back(false, t1, i, j);
                    predict_forw(false, t2, i-j, j);
                    for (i1 = 0; i1 < n; i1++) t[i][i1] += (t1[i1]+t2[i1])*a;
                }

                /* Scale undo */
                a = 1.0f / 1.230174105f;
                for (i = 0; i < nt - 2*j; i += 2*j) {
                    for (i1 = 0; i1 < n; i1++) t[i+j][i1] *= a;
                }
                if (i + j < nt) {
                    for (i1 = 0; i1 < n; i1++) t[i+j][i1] *= a;
                }
                for (i1 = 0; i1 < n; i1++) t[0][i1] /= a;
                for (i = 2*j; i < nt - j; i += 2*j) {
                    for (i1 = 0; i1 < n; i1++) t[i][i1] /= a;
                }

            } else {
                /* Forward biorthogonal adjoint */
                /* Scale */
                a = 1.230174105f;
                for (i = 0; i < nt - 2*j; i += 2*j) {
                    for (i1 = 0; i1 < n; i1++) t[i+j][i1] *= a;
                }
                if (i + j < nt) {
                    for (i1 = 0; i1 < n; i1++) t[i+j][i1] *= a;
                }
                for (i1 = 0; i1 < n; i1++) t[0][i1] /= a;
                for (i = 2*j; i < nt - j; i += 2*j) {
                    for (i1 = 0; i1 < n; i1++) t[i][i1] /= a;
                }

                /* Update 2 adjoint */
                a = 0.4435068522f;
                for (i = 2*j; i < nt - j; i += 2*j) {
                    for (i1 = 0; i1 < n; i1++) {
                        t1[i1] = t[i+j][i1];
                        t2[i1] = t[i-j][i1];
                    }
                    predict_back(false, t1, i, j);
                    predict_forw(false, t2, i-j, j);
                    for (i1 = 0; i1 < n; i1++) t[i][i1] -= (t1[i1]+t2[i1])*a;
                }
                for (i1 = 0; i1 < n; i1++) t1[i1] = t[j][i1];
                predict_back(false, t1, 0, j);
                for (i1 = 0; i1 < n; i1++) t[0][i1] -= 2*a*t1[i1];

                /* Predict 2 adjoint */
                a = 0.8829110762f;
                for (i = 0; i < nt - 2*j; i += 2*j) {
                    for (i1 = 0; i1 < n; i1++) {
                        t1[i1] = t[i][i1];
                        t2[i1] = t[i+2*j][i1];
                    }
                    predict_forw(false, t1, i, j);
                    predict_back(false, t2, i+j, j);
                    for (i1 = 0; i1 < n; i1++) t[i+j][i1] -= (t1[i1]+t2[i1])*a;
                }
                if (i + j < nt) {
                    for (i1 = 0; i1 < n; i1++) t1[i1] = t[i][i1];
                    predict_forw(false, t1, i, j);
                    for (i1 = 0; i1 < n; i1++) t[i+j][i1] -= 2*a*t1[i1];
                }

                /* Update 1 adjoint */
                a = 0.05298011854f;
                for (i = 2*j; i < nt - j; i += 2*j) {
                    for (i1 = 0; i1 < n; i1++) {
                        t1[i1] = t[i+j][i1];
                        t2[i1] = t[i-j][i1];
                    }
                    predict_back(false, t1, i, j);
                    predict_forw(false, t2, i-j, j);
                    for (i1 = 0; i1 < n; i1++) t[i][i1] += (t1[i1]+t2[i1])*a;
                }
                for (i1 = 0; i1 < n; i1++) t1[i1] = t[j][i1];
                predict_back(false, t1, 0, j);
                for (i1 = 0; i1 < n; i1++) t[0][i1] += 2*a*t1[i1];

                /* Predict 1 adjoint */
                a = 1.586134342f;
                for (i = 0; i < nt - 2*j; i += 2*j) {
                    for (i1 = 0; i1 < n; i1++) {
                        t1[i1] = t[i][i1];
                        t2[i1] = t[i+2*j][i1];
                    }
                    predict_forw(false, t1, i, j);
                    predict_back(false, t2, i+j, j);
                    for (i1 = 0; i1 < n; i1++) t[i+j][i1] += (t1[i1]+t2[i1])*a;
                }
                if (i + j < nt) {
                    for (i1 = 0; i1 < n; i1++) t1[i1] = t[i][i1];
                    predict_forw(false, t1, i, j);
                    for (i1 = 0; i1 < n; i1++) t[i+j][i1] += 2*a*t1[i1];
                }
            }
        }
    } else {
        /* Forward biorthogonal (non-adjoint) */
        for (j = nt / 2; j >= 1; j /= 2) {

            /* Undo scale */
            a = 1.0f / 1.230174105f;
            for (i = 0; i < nt - 2*j; i += 2*j)
                for (i1 = 0; i1 < n; i1++) t[i+j][i1] /= a;
            if (i + j < nt)
                for (i1 = 0; i1 < n; i1++) t[i+j][i1] /= a;
            for (i1 = 0; i1 < n; i1++) t[0][i1] *= a;
            for (i = 2*j; i < nt - j; i += 2*j)
                for (i1 = 0; i1 < n; i1++) t[i][i1] *= a;

            /* Undo update 2 */
            a = -0.4435068522f;
            for (i = 2*j; i < nt - j; i += 2*j) {
                for (i1 = 0; i1 < n; i1++) {
                    t1[i1] = t[i+j][i1];
                    t2[i1] = t[i-j][i1];
                }
                predict_back(false, t1, i, j);
                predict_forw(false, t2, i-j, j);
                for (i1 = 0; i1 < n; i1++) t[i][i1] += (t1[i1]+t2[i1])*a;
            }
            for (i1 = 0; i1 < n; i1++) t1[i1] = t[j][i1];
            predict_back(false, t1, 0, j);
            for (i1 = 0; i1 < n; i1++) t[0][i1] += 2*a*t1[i1];

            /* Undo predict 2 */
            a = -0.8829110762f;
            for (i = 0; i < nt - 2*j; i += 2*j) {
                for (i1 = 0; i1 < n; i1++) {
                    t1[i1] = t[i][i1];
                    t2[i1] = t[i+2*j][i1];
                }
                predict_forw(false, t1, i, j);
                predict_back(false, t2, i+j, j);
                for (i1 = 0; i1 < n; i1++) t[i+j][i1] += (t1[i1]+t2[i1])*a;
            }
            if (i + j < nt) {
                for (i1 = 0; i1 < n; i1++) t1[i1] = t[i][i1];
                predict_forw(false, t1, i, j);
                for (i1 = 0; i1 < n; i1++) t[i+j][i1] += 2*a*t1[i1];
            }

            /* Undo update 1 */
            a = 0.05298011854f;
            for (i = 2*j; i < nt - j; i += 2*j) {
                for (i1 = 0; i1 < n; i1++) {
                    t1[i1] = t[i+j][i1];
                    t2[i1] = t[i-j][i1];
                }
                predict_back(false, t1, i, j);
                predict_forw(false, t2, i-j, j);
                for (i1 = 0; i1 < n; i1++) t[i][i1] += (t1[i1]+t2[i1])*a;
            }
            for (i1 = 0; i1 < n; i1++) t1[i1] = t[j][i1];
            predict_back(false, t1, 0, j);
            for (i1 = 0; i1 < n; i1++) t[0][i1] += 2*a*t1[i1];

            /* Undo predict 1 */
            a = 1.586134342f;
            for (i = 0; i < nt - 2*j; i += 2*j) {
                for (i1 = 0; i1 < n; i1++) {
                    t1[i1] = t[i][i1];
                    t2[i1] = t[i+2*j][i1];
                }
                predict_forw(false, t1, i, j);
                predict_back(false, t2, i+j, j);
                for (i1 = 0; i1 < n; i1++) t[i+j][i1] += (t1[i1]+t2[i1])*a;
            }
            if (i + j < nt) {
                for (i1 = 0; i1 < n; i1++) t1[i1] = t[i][i1];
                predict_forw(false, t1, i, j);
                for (i1 = 0; i1 < n; i1++) t[i+j][i1] += 2*a*t1[i1];
            }
        }
    }
}


/* ================================================================== */
/*  Public API                                                         */
/* ================================================================== */

void seislet_init(int n1, int n2, bool inv1, bool unit1,
                  float eps, int order, char type)
{
    int   i, j;
    float wi;

    inv  = inv1;
    unit = unit1;
    n    = n1;

    /* n2 must be a power of 2 */
    for (nt = 1; nt < n2; nt *= 2) ;
    if (n2 != nt) err("seislet_init: n2=%d must be a power of 2", n2);

    t  = ealloc2float(n, nt);   /* was: sf_floatalloc2(n, nt) */
    t1 = ealloc1float(n);       /* was: sf_floatalloc(n)      */
    t2 = ealloc1float(n);       /* was: sf_floatalloc(n)      */

    predict_init(n, nt, eps * eps, order, 1, false);

    switch (type) {
        case 'h': transform = haar;          break;
        case 'l': transform = linear;        break;
        case 'b': transform = biorthogonal;  break;
        default:
            err("seislet_init: unknown type=%c (use h, l, or b)", type);
    }

    if (unit) {
        w    = ealloc1float(nt);   /* was: sf_floatalloc(nt) */
        w[0] = sqrtf((float)nt);
        wi   = 0.5f;
        for (j = 1; j <= nt / 2; j *= 2, wi *= 2) {
            for (i = 0; i < nt - j; i += 2*j) {
                w[i+j] = sqrtf(wi);
            }
        }
    }
}

void seislet_set(float **dip)
{
    d = dip;
}

void seislet_close(void)
{
    free(*t);
    free(t);
    free(t1);
    free(t2);
    if (unit) free(w);
    predict_close();
}

void seislet_lop(bool adj, bool add, int nx, int ny, float *x, float *y)
{
    int it, i, j, i1;

    adjnull(adj, add, nx, ny, x, y);   /* was: sf_adjnull(...) */

    if (adj) {
        for (it = 0; it < nx; it++) t[0][it] = y[it];
        for (it = nx; it < n*nt; it++) t[0][it] = 0.0f;
    } else {
        for (i1 = 0; i1 < n; i1++) t[0][i1] = x[i1];
        it = n;
        for (j = nt / 2; j >= 1; j /= 2) {
            for (i = 0; i < nt - j; i += 2*j) {
                for (i1 = 0; i1 < n; i1++) {
                    t[i+j][i1] = (it < ny) ? x[it++] : 0.0f;
                }
            }
        }
        if (unit) {
            for (it = 0; it < nt; it++)
                for (i1 = 0; i1 < n; i1++)
                    t[it][i1] = inv ? t[it][i1]/w[it] : t[it][i1]*w[it];
        }
    }

    transform(adj);

    if (adj) {
        if (unit) {
            for (it = 0; it < nt; it++)
                for (i1 = 0; i1 < n; i1++)
                    t[it][i1] *= w[it];
        }
        for (i1 = 0; i1 < n; i1++) x[i1] += t[0][i1];
        it = n;
        for (j = nt / 2; j >= 1; j /= 2) {
            for (i = 0; i < nt - j; i += 2*j) {
                for (i1 = 0; i1 < n; i1++) {
                    x[it] += t[i+j][i1];
                    if (++it >= ny) return;
                }
            }
        }
    } else {
        for (it = 0; it < nx; it++) y[it] += t[0][it];
    }
}

void seislet_destruct(bool adj, bool add, int nx, int ny, float *x, float *y)
{
    int it, i, j, i1;
    inv = (bool)!adj;

    adjnull(adj, add, nx, ny, x, y);   /* was: sf_adjnull(...) */

    if (adj) {
        for (i1 = 0; i1 < n; i1++) t[0][i1] = y[i1];
        it = n;
        for (j = nt / 2; j >= 1; j /= 2) {
            for (i = 0; i < nt - j; i += 2*j) {
                for (i1 = 0; i1 < n; i1++) {
                    t[i+j][i1] = (it < ny) ? y[it++] : 0.0f;
                }
            }
        }
        if (unit) {
            for (it = 0; it < nt; it++)
                for (i1 = 0; i1 < n; i1++)
                    t[it][i1] = inv ? t[it][i1]/w[it] : t[it][i1]*w[it];
        }
    } else {
        for (it = 0; it < nx; it++) t[0][it] = x[it];
        for (it = nx; it < n*nt; it++) t[0][it] = 0.0f;
    }

    transform((bool)!adj);

    if (adj) {
        for (it = 0; it < nx; it++) x[it] += t[0][it];
    } else {
        if (unit) {
            for (it = 0; it < nt; it++)
                for (i1 = 0; i1 < n; i1++)
                    t[it][i1] *= w[it];
        }
        for (i1 = 0; i1 < n; i1++) y[i1] += t[0][i1];
        it = n;
        for (j = nt / 2; j >= 1; j /= 2) {
            for (i = 0; i < nt - j; i += 2*j) {
                for (i1 = 0; i1 < n; i1++) {
                    y[it] += t[i+j][i1];
                    if (++it >= ny) return;
                }
            }
        }
    }
}

void seislet_construct(bool adj, bool add, int nx, int ny, float *x, float *y)
{
    int it, i, j, i1;
    inv = (bool)!adj;

    adjnull(adj, add, nx, ny, x, y);   /* was: sf_adjnull(...) */

    if (adj) {
        for (it = 0; it < nx; it++) t[0][it] = y[it];
        for (it = nx; it < n*nt; it++) t[0][it] = 0.0f;
    } else {
        for (i1 = 0; i1 < n; i1++) t[0][i1] = x[i1];
        it = n;
        for (j = nt / 2; j >= 1; j /= 2) {
            for (i = 0; i < nt - j; i += 2*j) {
                for (i1 = 0; i1 < n; i1++) {
                    t[i+j][i1] = (it < ny) ? x[it++] : 0.0f;
                }
            }
        }
        if (unit) {
            for (it = 0; it < nt; it++)
                for (i1 = 0; i1 < n; i1++)
                    t[it][i1] = inv ? t[it][i1]/w[it] : t[it][i1]*w[it];
        }
    }

    transform(adj);

    if (adj) {
        if (unit) {
            for (it = 0; it < nt; it++)
                for (i1 = 0; i1 < n; i1++)
                    t[it][i1] *= w[it];
        }
        for (i1 = 0; i1 < n; i1++) x[i1] += t[0][i1];
        it = n;
        for (j = nt / 2; j >= 1; j /= 2) {
            for (i = 0; i < nt - j; i += 2*j) {
                for (i1 = 0; i1 < n; i1++) {
                    x[it] += t[i+j][i1];
                    if (++it >= ny) return;
                }
            }
        }
    } else {
        for (it = 0; it < nx; it++) y[it] += t[0][it];
    }
}
