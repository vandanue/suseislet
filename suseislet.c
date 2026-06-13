/*
 * suseislet.c  --  Seislet transform for 2-D seismic panels
 *
 * STATUS: COMPLETE once apfilt.c is compiled.
 *
 * Implements the seislet lifting-scheme transform (Fomel 2006)
 * using plane-wave prediction along local dip.  Used for ground-roll
 * reduction: transform → threshold → inverse transform.
 *
 * USAGE:
 *   Forward (data → seislet domain):
 *     suseislet n2=64 dip=dip.su < data.su > seislet.su
 *
 *   Inverse (seislet domain → data):
 *     suseislet n2=64 dip=dip.su inv=1 < seislet.su > clean.su
 *
 * FULL WORKFLOW:
 *   sudip  < data.su > dip.su                          (estimate dip)
 *   suseislet n2=64 dip=dip.su < data.su > s.su        (forward)
 *   suthreshold scale=1.5 < s.su > t.su                (threshold)
 *   suseislet n2=64 dip=dip.su inv=1 < t.su > clean.su (inverse)
 *
 * DEPENDENCIES: seislet.c, predict.c, pwd.c, apfilt.c, suband.c, suutils.c
 */

#include <string.h>    /* memcpy                                     */
#include <stdlib.h>    /* free                                       */
#include <stdbool.h>   /* bool                                       */

#include "su.h"        /* gettr, puttr, fgettr, getpar*, ealloc*, err */
#include "segy.h"      /* segy struct                                 */
#include "seislet.h"
#include "suutils.h"   /* adjnull (used by seislet.c)                */

/* ------------------------------------------------------------------ */
char *sdoc[] = {
    " SUSEISLET - Seislet transform for 2-D seismic panels            ",
    "                                                                   ",
    " suseislet n2=N dip=dipfile < stdin > stdout [options]            ",
    "                                                                   ",
    " REQUIRED parameters:                                              ",
    "   n2=N        number of traces  (must be a POWER OF 2: 32,64,..) ",
    "   dip=file    SU file containing the local dip field              ",
    "               (same n1 and n2 as the input data)                  ",
    "                                                                   ",
    " Optional parameters:                                              ",
    "   inv=0       0 = forward transform (data → seislet domain)      ",
    "               1 = inverse transform (seislet domain → data)       ",
    "   type=b      wavelet type:                                        ",
    "                 b = biorthogonal  (best quality, CDF 9/7)          ",
    "                 l = linear                                         ",
    "                 h = Haar          (simplest)                       ",
    "   eps=0.01    regularization parameter for plane-wave prediction   ",
    "   order=1     accuracy order of the all-pass filter (1 or 2)      ",
    "   unit=0      0 = no normalization                                 ",
    "               1 = orthonormal (unit-norm) scaling weights          ",
    "                                                                   ",
    " Example (ground-roll removal):                                    ",
    "   sudip  < shot.su > dip.su                                       ",
    "   suseislet n2=64 dip=dip.su           < shot.su  > seislet.su   ",
    "   suthreshold scale=1.5                < seislet.su > thresh.su  ",
    "   suseislet n2=64 dip=dip.su inv=1     < thresh.su > clean.su    ",
    "                                                                   ",
    NULL
};
/* ------------------------------------------------------------------ */


int main(int argc, char **argv)
{
    /* --- variables --- */
    int    n1;           /* samples per trace (from header)           */
    int    n2;           /* number of traces  (must be power of 2)    */
    int    ntotal;       /* n1 * n2                                   */
    int    inv;          /* 0=forward, 1=inverse                      */
    int    order;        /* all-pass filter accuracy order             */
    int    unit;         /* unit-norm weights flag                     */
    float  eps;          /* regularization                             */
    char  *dipfile;      /* path to SU dip file                        */
    char  *typestr;      /* wavelet type string ("b", "l", or "h")    */
    char   type_char;    /* first character of typestr                 */

    segy   tr;           /* one seismic trace (header + data)         */
    segy   dtr;          /* one dip trace                              */
    FILE  *dipfp;        /* file handle for dip file                   */

    float **data2d;      /* data2d[n2][n1] — input panel (contiguous) */
    float **dip2d;       /* dip2d[n2][n1]  — dip field                */
    float  *out_flat;    /* flat output buffer [n1*n2]                 */

    int    i1, i2, nread;

    /* ---- SU boilerplate (always first two lines) ---- */
    initargs(argc, argv);
    requestdoc(1);

    /* ---- required parameters ---- */
    if (!getparint("n2", &n2))
        err("n2= is required  (number of traces, must be a power of 2)");
    if (!getparstring("dip", &dipfile))
        err("dip= is required  (SU file with the local dip field)");

    /* ---- optional parameters ---- */
    if (!getparint("inv",     &inv))   inv   = 0;
    if (!getparfloat("eps",   &eps))   eps   = 0.01f;
    if (!getparint("order",   &order)) order = 1;
    if (!getparint("unit",    &unit))  unit  = 0;
    typestr = "b";                     /* default: biorthogonal        */
    getparstring("type", &typestr);
    type_char = typestr[0];

    /* ---- validate n2 is a power of 2 ---- */
    {
        int tmp = n2;
        while (tmp > 1) {
            if (tmp % 2 != 0)
                err("n2=%d is not a power of 2 (try 32, 64, 128, ...)", n2);
            tmp /= 2;
        }
    }

    /* ============================================================
     * STEP 1 — read all input traces from stdin into data2d
     * ============================================================ */

    /* Read first trace to learn n1 */
    if (!gettr(&tr))
        err("no input traces found on stdin");
    n1     = (int) tr.ns;
    ntotal = n1 * n2;

    /* Allocate 2D arrays (contiguous memory blocks) */
    data2d   = ealloc2float(n1, n2);   /* float[n2][n1] */
    dip2d    = ealloc2float(n1, n2);   /* float[n2][n1] */
    out_flat = ealloc1float(ntotal);   /* float[n1*n2]  */

    /* Store the first trace we already read */
    memcpy(data2d[0], tr.data, n1 * sizeof(float));
    nread = 1;

    /* Read the remaining traces */
    while (nread < n2 && gettr(&tr)) {
        memcpy(data2d[nread], tr.data, n1 * sizeof(float));
        nread++;
    }

    /* Warn + zero-pad if input is shorter than n2 */
    if (nread < n2) {
        warn("suseislet: read %d traces but n2=%d — padding with zeros",
             nread, n2);
        for (i2 = nread; i2 < n2; i2++)
            for (i1 = 0; i1 < n1; i1++)
                data2d[i2][i1] = 0.0f;
    }

    /* ============================================================
     * STEP 2 — read dip field from dip file
     * ============================================================ */
    dipfp = fopen(dipfile, "rb");
    if (!dipfp)
        err("suseislet: cannot open dip file '%s'", dipfile);

    for (i2 = 0; i2 < n2; i2++) {
        if (!fgettr(dipfp, &dtr))
            err("suseislet: dip file has fewer than n2=%d traces", n2);
        memcpy(dip2d[i2], dtr.data, n1 * sizeof(float));
    }
    fclose(dipfp);

    /* ============================================================
     * STEP 3 — initialize and apply seislet transform
     *
     * Convention used here:
     *   seislet_lop(adj=true,  ..., x=out, y=in_data)
     *     → reads data (y), writes seislet coefficients (x)
     *     → this is the FORWARD (analysis) transform
     *
     *   seislet_lop(adj=false, ..., x=in_coeff, y=out_data)
     *     → reads seislet coefficients (x), writes data (y)
     *     → this is the INVERSE (synthesis) transform
     *
     * The inv flag in seislet_init controls which lifting steps
     * are used internally (important for biorthogonal wavelets).
     * ============================================================ */

    seislet_init(n1, n2,
                 (bool)(inv != 0),   /* inv1: true for inverse       */
                 (bool)(unit != 0),  /* unit: orthonormal weights     */
                 eps, order, type_char);

    seislet_set(dip2d);

    if (!inv) {
        /*
         * FORWARD transform (data → seislet coefficients):
         *   adj = true  → reads from y (= data2d[0] in natural order)
         *                 writes to  x (= out_flat   in seislet order)
         */
        seislet_lop(true,  false, ntotal, ntotal, out_flat, data2d[0]);
    } else {
        /*
         * INVERSE transform (seislet coefficients → data):
         *   adj = false → reads from x (= data2d[0] in seislet order)
         *                 writes to  y (= out_flat   in natural order)
         */
        seislet_lop(false, false, ntotal, ntotal, data2d[0], out_flat);
    }

    /* ============================================================
     * STEP 4 — write output traces
     * ============================================================ */

    /*
     * Reuse tr as a header template (it holds the last read header).
     * Update the per-trace fields and copy the output data.
     *
     * Output layout:
     *   out_flat[0      .. n1-1  ] = trace 0 (smooth component if forward)
     *   out_flat[n1     .. 2n1-1 ] = trace 1
     *   ...
     *   out_flat[(n2-1)*n1 .. n2*n1-1] = trace n2-1
     */
    tr.ns = (unsigned short) n1;
    for (i2 = 0; i2 < n2; i2++) {
        tr.tracl = i2 + 1;
        tr.tracr = i2 + 1;
        memcpy(tr.data, &out_flat[i2 * n1], n1 * sizeof(float));
        puttr(&tr);
    }

    /* ---- clean up ---- */
    seislet_close();
    free(out_flat);
    free(data2d[0]); free(data2d);
    free(dip2d[0]);  free(dip2d);

    return 0;
}
