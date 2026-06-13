/*
 * threshold.c  --  IQR-based amplitude thresholding
 *
 * Ported from Madagascar (Copyright 2008 University of Texas at Austin)
 * to Seismic Unix.  STATUS: COMPLETE — no missing dependencies.
 *
 * CHANGES FROM ORIGINAL:
 *   Line  7  #include <rsf.h>                 → #include "su.h" + stdlib + string + math
 *   Line 19  ww = sf_floatalloc(n)            → ww = ealloc1float(n)
 *   Line 27  sf_quantile(ceilf(0.25*n),n,ww)  → my_quantile(...)  (our qsort version)
 *   Line 29  sf_quantile(floorf(0.75*n),n,ww) → my_quantile(...)
 *
 * Everything else is identical to the Madagascar original.
 */

#include <math.h>     /* ceilf, floorf                       */
#include <string.h>   /* memcpy                               */
#include <stdlib.h>   /* qsort, free                         */

#include "su.h"       /* ealloc1float, err (replaces rsf.h)  */
#include "threshold.h"

/* ---- module-level state (private) ---- */
static int   n;
static float *ww, s, dmin, dmax;


/* ==================================================================
 * my_quantile  --  replacement for sf_quantile()
 *
 * Returns the k-th smallest value in arr[0..n-1].
 * Strategy: copy to a temp buffer, sort, return arr[k].
 * sf_quantile did the same thing internally using a partial sort.
 * ================================================================== */
static int cmp_float(const void *a, const void *b)
/* Comparison for qsort: ascending order */
{
    float fa = *(const float *)a;
    float fb = *(const float *)b;
    return (fa > fb) - (fa < fb);   /* -1, 0, or +1 */
}

static float my_quantile(int k, int n, float *arr)
/* Find k-th smallest value; arr is not modified */
{
    float *tmp;
    float val;

    tmp = ealloc1float(n);          /* was: sf_floatalloc(n) */
    memcpy(tmp, arr, n * sizeof(float));
    qsort(tmp, n, sizeof(float), cmp_float);
    val = tmp[k];
    free(tmp);
    return val;
}


/* ==================================================================
 * Public API  (unchanged algorithm from Madagascar)
 * ================================================================== */

void threshold_init(int n1, float scale)
/*< allocate and set scale factor >*/
{
    n = n1;
    s = scale;
    ww = ealloc1float(n);   /* was: sf_floatalloc(n) */
}

void threshold_set(const float *data)
/*< compute threshold bounds from data using IQR method >*/
{
    int   i;
    float q1, q3;

    for (i = 0; i < n; i++) {
        ww[i] = data[i];
    }

    /* was: sf_quantile(ceilf(0.25*n), n, ww) */
    q1 = my_quantile((int)ceilf (0.25f * n), n, ww);
    q3 = my_quantile((int)floorf(0.75f * n), n, ww);

    dmin = q1 - s * (q3 - q1);
    dmax = q3 + s * (q3 - q1);
}

void threshold_close(void)
/*< free allocated storage >*/
{
    free(ww);
}

void threshold(float *data)
/*< apply thresholding in-place >*/
{
    int   i;
    float d;

    for (i = 0; i < n; i++) {
        d = data[i];
        if      (d < dmin) { data[i] -= dmin; }
        else if (d > dmax) { data[i] -= dmax; }
        else               { data[i]  = 0.0f; }
    }
}
