/*
 * dip2.c  --  2-D local dip estimation using plane-wave destruction
 *
 * Ported from Madagascar (Copyright 2004 University of Texas at Austin)
 * to Seismic Unix.  STATUS: COMPLETE.
 *
 * CHANGES FROM ORIGINAL:
 *   #include <rsf.h>                   → SU headers + stdbool + float.h
 *   #include "div2.h"                  → same (our ported div2.c)
 *   #include "allp2.h"                 → same (our ported allp2.c)
 *   sf_floatalloc2(n1, n2)             → ealloc2float(n1, n2)
 *   sf_warning("fmt", ...)             → warn("fmt", ...)
 *
 *   allpass2_init(nw,nj,n1,n2,p) [5-arg Madagascar version]
 *   → allpass2_init(nw,nj,n1,n2,false,p) [6-arg, our allp2.c]
 *      (drift=false is the standard non-drifting mode)
 *
 * All algorithm logic is identical to the Madagascar original.
 */

#include <math.h>      /* sqrtf, fabsf, expf     */
#include <float.h>     /* FLT_EPSILON            */
#include <stdlib.h>    /* free                   */
#include <stdbool.h>

#include "su.h"        /* ealloc2float, warn     */
#include "suutils.h"
#include "div2.h"
#include "allp2.h"
#include "dip2.h"

/* ---- module-level state (private) ---- */
static float **u1, **u2, **dp;
static int    n1, n2, n;
static bool   sign;


void dip2_init(int niter, int nx, int ny,
               float fx, float fy,
               bool sign1, bool gauss, bool verb)
/*< initialise dip estimator >*/
{
    n1 = nx;
    n2 = ny;
    n  = n1 * n2;

    u1 = ealloc2float(n1, n2);   /* was: sf_floatalloc2(n1, n2) */
    u2 = ealloc2float(n1, n2);
    dp = ealloc2float(n1, n2);

    div2_init(n1, n2, fx, fy, niter, gauss, verb);
    sign = sign1;
}


void dip2_close(void)
/*< free allocated storage >*/
{
    free(u1[0]); free(u1);
    free(u2[0]); free(u2);
    free(dp[0]); free(dp);
    div2_close();
}


void dip2(int niter, int nw, int nj, bool verb,
          float **u, float **p, bool **mask)
/*< estimate local dip field >*/
{
    int        i, iter;
    float      mean, usum, psum, ui, dpi, pi;
    allpas2    ap;

    /*
     * allp2.c uses 6 arguments: allpass2_init(nw, nj, nx, ny, drift, pp)
     * The original dip2.c from Madagascar passes 5 (no drift argument).
     * We add drift=false — the standard non-drifting plane-wave filter.
     */
    ap = allpass2_init(nw, nj, n1, n2, false, p);

    for (iter = 0; iter < niter; iter++) {

        /*
         * allpass21(der, ap, input, output)
         *   der=false → apply plane-wave filter  → u2 = D·u
         *   der=true  → apply filter derivative  → u1 = dD/dp·u
         */
        allpass21(false, ap, u, u2);
        allpass21(true,  ap, u, u1);

        /* RMS normalisation of u1 */
        mean = 0.0f;
        for (i = 0; i < n; i++) {
            ui    = u1[0][i];
            mean += ui * ui;
        }
        if (mean == 0.0f) return;    /* converged or degenerate */
        mean = sqrtf(mean / n);

        usum = 0.0f;
        psum = 0.0f;

        for (i = 0; i < n; i++) {
            u1[0][i] /= mean;
            u2[0][i] /= mean;
            if (verb) {
                usum += u2[0][i] * u2[0][i];
                psum += p[0][i];
            }
        }

        /* was: if (verb) sf_warning(...) */
        if (verb) warn("iter %d: misfit=%g  mean_dip=%g",
                       iter+1, sqrtf(usum/n), psum/n);

        /* Zero out constrained (masked) samples */
        if (NULL != mask) {
            for (i = 0; i < n; i++) {
                if (mask[0][i]) {
                    u1[0][i] = 0.0f;
                    u2[0][i] = 0.0f;
                }
            }
        }

        /* Smooth dip update via regularised division */
        div2(u2[0], u1[0], dp[0]);

        /* Update dip field */
        for (i = 0; i < n; i++) {
            dpi = dp[0][i];
            pi  = p[0][i];

            if (sign &&
                fabsf(pi) > FLT_EPSILON &&
                fabsf(pi) > fabsf(dpi)) {
                /*
                 * Multiplicative update (preserves sign of dip).
                 * Equivalent to: p ← p · exp(dp/p)
                 */
                p[0][i] *= expf(dpi / pi);
            } else {
                /* Additive update */
                p[0][i] += dpi;
            }
        }
    } /* iter */
}
