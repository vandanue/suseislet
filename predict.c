/*
 * predict.c  --  Trace prediction with plane-wave destruction
 *
 * Ported from Madagascar (Copyright 2004 University of Texas at Austin)
 * to Seismic Unix.
 *
 * STATUS: Ported. CANNOT LINK yet — needs apfilt.c (via pwd.c).
 *
 * CHANGES FROM ORIGINAL:
 *   #include <rsf.h>                → SU headers
 *   sf_bands slv                   → su_bands slv  (from suband.h)
 *   sf_banded_init(n1, nb)         → suband_init(n1, nb)
 *   sf_banded_define(slv,diag,off) → suband_define(slv, diag, offd)
 *   sf_banded_solve(slv, trace)    → suband_solve(slv, trace)
 *   sf_banded_close(slv)           → suband_close(slv)
 *   sf_floatalloc(n)               → ealloc1float(n)
 *   sf_floatalloc2(n1, nb)         → ealloc2float(n1, nb)
 *   sf_error("msg",...)            → err("msg",...)
 *   sf_adjnull(adj,add,nx,ny,x,y)  → adjnull(adj,add,nx,ny,x,y)
 *
 * All algorithm code (regularization, predict_step, etc.) is unchanged.
 */

#include <stdbool.h>
#include <stdlib.h>     /* free */

#include "su.h"         /* ealloc1float, ealloc2float, err */
#include "suutils.h"    /* adjnull                          */
#include "suband.h"     /* su_bands, suband_*               */
#include "predict.h"
#include "pwd.h"

/* ---- module-level state (private) ---- */
static int      n1, n2, nb, k2;
static su_bands slv;                       /* was: sf_bands slv      */
static float   *diag, **offd, eps, eps2;
static float  **dip, *tt;
static pwd      w1, w2;

static void stepper(bool adj, int i2);     /* forward declaration    */


/* ================================================================== */
void predict_init(int nx, int ny, float e, int nw, int k, bool two)
/*< initialize >*/
{
    n1  = nx;
    n2  = ny;
    nb  = 2*nw;
    eps = e;
    eps2= e;

    slv  = suband_init(n1, nb);            /* was: sf_banded_init    */
    diag = ealloc1float(n1);               /* was: sf_floatalloc     */
    offd = ealloc2float(n1, nb);           /* was: sf_floatalloc2    */

    w1 = pwd_init(n1, nw);
    w2 = two ? pwd_init(n1, nw) : NULL;

    tt = NULL;
    k2 = k;

    if (k2 > n2-1) err("predict_init: k2=%d > n2-1=%d", k2, n2-1);
}


/* ================================================================== */
void predict_close(void)
/*< free allocated storage >*/
{
    suband_close(slv);           /* was: sf_banded_close */
    free(diag);
    free(offd[0]);               /* free data block */
    free(offd);                  /* free pointer array */
    pwd_close(w1);
    if (NULL != w2) pwd_close(w2);
    if (NULL != tt) free(tt);
}


/* ================================================================== */
static void regularization(void)
/*< fill diag and offd with 4th-order Laplacian regularization >*/
{
    int i1, ib;

    for (i1 = 0; i1 < n1; i1++) {
        diag[i1]    =  6.0f * eps;
        offd[0][i1] = -4.0f * eps;
        offd[1][i1] =         eps;
        for (ib = 2; ib < nb; ib++) {
            offd[ib][i1] = 0.0f;
        }
    }

    /* boundary corrections */
    diag[0]    = diag[n1-1]   = eps2 + eps;
    diag[1]    = diag[n1-2]   = eps2 + 5.0f*eps;
    offd[0][0] = offd[0][n1-2] = -2.0f*eps;
}


/* ================================================================== */
void predict_step(bool adj, bool forw, float *trace, const float *pp)
/*< one prediction step: solves (R + A^T A) trace = rhs >*/
{
    float t0, t1, t2, t3;

    regularization();
    pwd_define(forw, w1, pp, diag, offd);      /* add PWD to matrix  */
    suband_define(slv, diag, offd);            /* LDL^T factor       */

    if (adj) suband_solve(slv, trace);         /* solve (adjoint)    */

    /* save boundary values before pwd_set modifies trace */
    t0 = trace[0];
    t1 = trace[1];
    t2 = trace[n1-2];
    t3 = trace[n1-1];

    pwd_set(adj, w1, trace, trace, diag);      /* apply PWD operator */

    /* add boundary regularization */
    trace[0]    += eps2 * t0;
    trace[1]    += eps2 * t1;
    trace[n1-2] += eps2 * t2;
    trace[n1-1] += eps2 * t3;

    if (!adj) suband_solve(slv, trace);        /* solve (forward)    */
}


/* ================================================================== */
void predict1_step(bool forw, float *trace1, const float *pp,
                   float *trace)
/*< prediction step: trace1 → trace >*/
{
    float t0, t1, t2, t3;

    regularization();
    pwd_define(forw, w1, pp, diag, offd);
    suband_define(slv, diag, offd);

    t0 = trace1[0];
    t1 = trace1[1];
    t2 = trace1[n1-2];
    t3 = trace1[n1-1];

    pwd_set(false, w1, trace1, trace, diag);

    trace[0]    += eps2 * t0;
    trace[1]    += eps2 * t1;
    trace[n1-2] += eps2 * t2;
    trace[n1-1] += eps2 * t3;

    suband_solve(slv, trace);
}


/* ================================================================== */
void predict_set(float **dip1)
/*< set the global slope field for predict_lop >*/
{
    dip = dip1;
    if (NULL == tt) tt = ealloc1float(n1);     /* was: sf_floatalloc */
}


/* ================================================================== */
static void stepper(bool adj, int i2)
/*< one step using the global dip field >*/
{
    if (i2 < k2) {
        predict_step(adj, false, tt, dip[k2-1-i2]);
    } else if (i2 < n2+k2-1) {
        predict_step(adj, true,  tt, dip[i2-k2]);
    } else {
        predict_step(adj, false, tt, dip[2*n2+k2-3-i2]);
    }
}


/* ================================================================== */
void predict_lop(bool adj, bool add, int nx, int ny,
                 float *xx, float *yy)
/*< seislet prediction as a linear operator over all traces >*/
{
    int i1, i2;

    if (nx != ny || nx != n1*n2)
        err("predict_lop: wrong dimensions");

    adjnull(adj, add, nx, ny, xx, yy);  /* was: sf_adjnull */

    for (i1 = 0; i1 < n1; i1++) tt[i1] = 0.0f;

    if (adj) {
        for (i2 = n2-1; i2 >= 0; i2--) {
            predict_step(true, true, tt, dip[i2]);
            for (i1 = 0; i1 < n1; i1++) tt[i1] += yy[i1+i2*n1];
            for (i1 = 0; i1 < n1; i1++) xx[i1+i2*n1] += tt[i1];
        }
    } else {
        for (i2 = 0; i2 < n2; i2++) {
            for (i1 = 0; i1 < n1; i1++) tt[i1] += xx[i1+i2*n1];
            for (i1 = 0; i1 < n1; i1++) yy[i1+i2*n1] += tt[i1];
            predict_step(false, true, tt, dip[i2]);
        }
    }
}
