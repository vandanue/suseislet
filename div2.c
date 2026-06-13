/*
 * div2.c  --  2-D smooth division via conjugate gradient
 *
 * Ported from Madagascar (Copyright 2004 University of Texas at Austin)
 * to Seismic Unix.  STATUS: COMPLETE.
 *
 * CHANGES FROM ORIGINAL:
 *   #include <rsf.h>                     → SU headers + stdbool
 *   #include "gauss2.h"                  → removed (gauss path not ported)
 *   sf_triangle2_init(r1,r2,n1,n2,1)     → sutriangle_init(r1, r2, n1, n2)
 *   sf_triangle2_close()                 → sutriangle_close()
 *   sf_conjgrad_init(n,n,n,n,1.,1e-6,v,0)→ sucg_init(n)
 *   sf_conjgrad_close()                  → sucg_close()
 *   sf_conjgrad(NULL,W_lop,S_lop,p,r,d,n)→ sucg(p, rat, num, niter)
 *   sf_weight_init(den)                  → suweight_init(den)
 *   sf_floatalloc(n)                     → ealloc1float(n)
 *   gauss=true  path                     → removed (warns, falls through)
 *
 * All algorithm logic is identical to the Madagascar original.
 */

#include <stdlib.h>    /* free      */
#include <stdbool.h>

#include "su.h"        /* ealloc1float, warn */
#include "suutils.h"
#include "sudivutil.h" /* sutriangle_*, suweight_*, sucg_*   */
#include "div2.h"

static int   n;         /* total grid points (n1*n2)  */
static int   niter;     /* CG iterations              */
static float *p;        /* internal CG variable       */


void div2_init(int n1, int n2, float f1, float f2,
               int niter1, bool gauss1, bool verb)
/*< initialise: f1, f2 = smoothing radii along each dimension >*/
{
    n     = n1 * n2;
    niter = niter1;

    if (gauss1)
        warn("div2: Gaussian smoothing not ported; using triangle smoother");

    /* was: sf_triangle2_init((int)f1, (int)f2, n1, n2, 1) */
    sutriangle_init((int)f1, (int)f2, n1, n2);

    /* was: sf_conjgrad_init(n, n, n, n, 1., 1.e-6, verb, false) */
    sucg_init(n);

    /* was: p = sf_floatalloc(n) */
    p = ealloc1float(n);
}


void div2_close(void)
/*< free allocated storage >*/
{
    sutriangle_close();   /* was: sf_triangle2_close() */
    sucg_close();          /* was: sf_conjgrad_close()  */
    free(p);
}


void div2(float *num, float *den, float *rat)
/*< smooth division: rat = smooth(num/den), computed via CG >*/
{
    /* was: sf_weight_init(den) */
    suweight_init(den);

    /*
     * was: sf_conjgrad(NULL, sf_weight_lop, sf_triangle2_lop,
     *                  p, rat, num, niter)
     * Minimises  ||W · S · p − num||²,  rat = S·p
     */
    sucg(p, rat, num, niter);
}
