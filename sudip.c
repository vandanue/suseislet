/*
 * sudip.c  --  2-D local dip estimation using plane-wave destruction
 *
 * STATUS: COMPLETE.
 *
 * Estimates the local dip field from a 2-D seismic panel.
 * The dip output is used as input to suseislet.
 *
 * USAGE:
 *   sudip < data.su > dip.su [options]
 *
 * FULL WORKFLOW:
 *   sudip  n2=64 < shot.su > dip.su
 *   suseislet n2=64 dip=dip.su < shot.su > seislet.su
 *   suthreshold scale=1.5 < seislet.su > thresh.su
 *   suseislet n2=64 dip=dip.su inv=1 < thresh.su > clean.su
 *
 * DEPENDENCIES:
 *   dip2.c, allp2.c, div2.c, sudivutil.c, apfilt.c, suutils.c
 */

#include <string.h>    /* memcpy   */
#include <stdlib.h>    /* free     */
#include <stdbool.h>

#include "su.h"        /* gettr, puttr, getpar*, ealloc*, warn, err */
#include "segy.h"      /* segy struct                                */
#include "suutils.h"
#include "dip2.h"

/* ------------------------------------------------------------------ */
char *sdoc[] = {
    " SUDIP - 2-D local dip estimation (plane-wave destruction)        ",
    "                                                                    ",
    " sudip < stdin > stdout [options]                                   ",
    "                                                                    ",
    " Required parameters:                                               ",
    "   n2=N        number of traces in the panel                        ",
    "                                                                    ",
    " Optional parameters:                                               ",
    "   niter=5     number of outer dip-update iterations               ",
    "   liter=20    number of inner CG (smoothing) iterations           ",
    "   nw=1        plane-wave filter order  (1 or 2)                   ",
    "   nj=1        filter stretch for aliasing (1=no stretch)          ",
    "   p0=0        initial dip estimate (applied to all samples)       ",
    "   rect1=5     smoothing radius along samples (time direction)      ",
    "   rect2=5     smoothing radius along traces (space direction)      ",
    "   sign=0      0 = additive dip update                              ",
    "               1 = multiplicative update (preserves dip sign)       ",
    "   verb=0      0 = silent                                           ",
    "               1 = print convergence info each iteration            ",
    "                                                                    ",
    " Output:                                                            ",
    "   One SU trace per input trace, containing the local dip value    ",
    "   (samples per trace) at each time sample.                         ",
    "                                                                    ",
    " Example:                                                           ",
    "   sudip n2=64 rect1=5 rect2=5 niter=5 < shot.su > dip.su         ",
    "                                                                    ",
    NULL
};
/* ------------------------------------------------------------------ */


int main(int argc, char **argv)
{
    /* ---- parameters ---- */
    int   n2;           /* number of traces in panel              */
    int   niter;        /* outer dip-update iterations            */
    int   liter;        /* inner CG iterations                    */
    int   nw;           /* plane-wave filter order                */
    int   nj;           /* filter stretch                         */
    int   rect1, rect2; /* smoothing radii                        */
    int   sign_i, verb_i;
    float p0;           /* initial dip                            */
    bool  sign, verb;

    /* ---- data ---- */
    segy    tr;
    int     n1;         /* samples per trace (from header)        */
    int     i1, i2;

    float **data;       /* input panel  data[n2][n1]              */
    float **dip;        /* output dip   dip[n2][n1]               */
    bool  **mask;       /* null mask (not used; pass NULL)         */
    int     nread;

    /* ---- SU boilerplate ---- */
    initargs(argc, argv);
    requestdoc(1);

    /* ---- required parameter ---- */
    if (!getparint("n2", &n2))
        err("n2= is required (number of traces in the panel)");

    /* ---- optional parameters ---- */
    if (!getparint  ("niter",  &niter))  niter  = 5;
    if (!getparint  ("liter",  &liter))  liter  = 20;
    if (!getparint  ("nw",     &nw))     nw     = 1;
    if (!getparint  ("nj",     &nj))     nj     = 1;
    if (!getparfloat("p0",     &p0))     p0     = 0.0f;
    if (!getparint  ("rect1",  &rect1))  rect1  = 5;
    if (!getparint  ("rect2",  &rect2))  rect2  = 5;
    if (!getparint  ("sign",   &sign_i)) sign_i = 0;
    if (!getparint  ("verb",   &verb_i)) verb_i = 0;
    sign = (bool) sign_i;
    verb = (bool) verb_i;

    /* ============================================================
     * STEP 1 — read all traces into data[n2][n1]
     * ============================================================ */
    if (!gettr(&tr))
        err("sudip: no input traces found on stdin");
    n1 = (int) tr.ns;

    data = ealloc2float(n1, n2);
    dip  = ealloc2float(n1, n2);
    mask = NULL;          /* no hard constraints; can extend later  */

    /* Copy first trace */
    memcpy(data[0], tr.data, n1 * sizeof(float));
    nread = 1;

    /* Read remaining traces */
    while (nread < n2 && gettr(&tr)) {
        memcpy(data[nread], tr.data, n1 * sizeof(float));
        nread++;
    }
    if (nread < n2) {
        warn("sudip: read %d traces but n2=%d — padding with zeros",
             nread, n2);
        for (i2 = nread; i2 < n2; i2++)
            for (i1 = 0; i1 < n1; i1++)
                data[i2][i1] = 0.0f;
    }

    /* ============================================================
     * STEP 2 — initialise dip with p0
     * ============================================================ */
    for (i2 = 0; i2 < n2; i2++)
        for (i1 = 0; i1 < n1; i1++)
            dip[i2][i1] = p0;

    /* ============================================================
     * STEP 3 — estimate dip
     *
     * dip2_init sets up the div2 solver.
     *   liter  = CG iterations inside div2 (inner)
     *   rect1  = smoothing along time  (samples)
     *   rect2  = smoothing along space (traces)
     *   gauss  = false → use triangle smoother (Gaussian not ported)
     *
     * dip2() runs niter outer iterations of:
     *   1. Apply plane-wave filter and its derivative
     *   2. Normalise
     *   3. Solve for dip update via smooth division (div2)
     *   4. Update dip field
     * ============================================================ */
    dip2_init(liter, n1, n2,
              (float) rect1, (float) rect2,
              sign, false, verb);

    dip2(niter, nw, nj, verb, data, dip, mask);

    dip2_close();

    /* ============================================================
     * STEP 4 — write dip traces to stdout
     *
     * Re-use tr as a header template.
     * tr.data is overwritten with the dip values for each trace.
     * ============================================================ */
    tr.ns = (unsigned short) n1;
    for (i2 = 0; i2 < n2; i2++) {
        tr.tracl = i2 + 1;
        tr.tracr = i2 + 1;
        memcpy(tr.data, dip[i2], n1 * sizeof(float));
        puttr(&tr);
    }

    /* ---- clean up ---- */
    free(data[0]); free(data);
    free(dip[0]);  free(dip);

    return 0;
}
