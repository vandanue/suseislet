/*
 * apfilt.c  --  All-pass plane-wave destruction filter coefficients
 *
 * Ported from Madagascar (Copyright 2004 University of Texas at Austin)
 * to Seismic Unix.
 *
 * STATUS: COMPLETE. No remaining dependencies.
 *
 * CHANGES FROM ORIGINAL (algorithm is 100% identical):
 *   #include <rsf.h>                          → #include <stdlib.h>
 *   b = (double*) sf_alloc(n+1,sizeof(double)) → malloc + null check
 *
 * NOTE: Uses double precision internally for numerical accuracy.
 * The filter coefficients implement Wilson's all-pass approximation
 * to a fractional-sample shift (slope p), computed using binomial
 * expansion. These are called by pwd.c (passfilter, aderfilter).
 */

#include <stdlib.h>   /* malloc, free */
#include "su.h"       /* err()        */
#include "apfilt.h"

static int     n;     /* filter order = 2*nw */
static double *b;     /* binomial coefficients [n+1] */


void apfilt_init(int nw)
/*< initialize filter of order nw; call once before passfilter/aderfilter >*/
{
    int    j, k;
    double bk;

    n = nw * 2;

    /* was: b = (double*) sf_alloc(n+1, sizeof(double)) */
    b = (double*) malloc((n+1) * sizeof(double));
    if (!b) err("apfilt_init: malloc failed");

    /* Compute binomial base coefficients b[k] */
    for (k = 0; k <= n; k++) {
        bk = 1.0;
        for (j = 0; j < n; j++) {
            if (j < n-k) {
                bk *= (k + j + 1.0) / (2 * (2*j+1) * (j+1));
            } else {
                bk *= 1.0 / (2 * (2*j+1));
            }
        }
        b[k] = bk;
    }
}


void apfilt_close(void)
/*< free allocated storage >*/
{
    free(b);
}


void passfilter(float p, float *a)
/*< compute all-pass filter coefficients for slope p >*/
/*  output: a[0..n] (n+1 coefficients) */
{
    int    j, k;
    double ak;

    for (k = 0; k <= n; k++) {
        ak = b[k];
        for (j = 0; j < n; j++) {
            if (j < n-k) {
                ak *= (n - j - p);
            } else {
                ak *= (p + j + 1);
            }
        }
        a[k] = (float) ak;   /* downcast to float for use in pwd.c / allp2.c */
    }
}


void aderfilter(float p, float *a)
/*< compute derivative of all-pass coefficients with respect to slope p >*/
/*  output: a[0..n] (n+1 coefficients) */
{
    int    i, j, k;
    double ak, ai;

    for (k = 0; k <= n; k++) {
        ak = 0.0;
        for (i = 0; i < n; i++) {
            ai = -1.0;
            for (j = 0; j < n; j++) {
                if (j != i) {
                    if (j < n-k) {
                        ai *= (n - j - p);
                    } else {
                        ai *= (p + j + 1);
                    }
                } else if (j < n-k) {
                    ai *= (-1);
                }
            }
            ak += ai;
        }
        a[k] = (float)(ak * b[k]);
    }
}
