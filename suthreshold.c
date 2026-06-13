/*
 * suthreshold.c  --  Apply IQR-based amplitude thresholding
 *
 * STATUS: COMPLETE.  Compile and use right now.
 *
 * USAGE:
 *   suthreshold < data.su > thresholded.su scale=1.5
 *
 * In the seislet ground-roll removal workflow this sits between
 * the forward and inverse seislet transforms:
 *
 *   sudip  < data.su > dip.su
 *   suseislet dip=dip.su < data.su > seislet_domain.su
 *   suthreshold scale=1.5 < seislet_domain.su > thresholded.su
 *   suseislet inv=1 dip=dip.su < thresholded.su > clean.su
 *
 * DEPENDENCIES: threshold.c, suutils.c
 */

#include "su.h"       /* initargs, requestdoc, gettr, puttr, getparfloat */
#include "segy.h"     /* segy struct  (tr.ns, tr.data, ...)               */
#include "threshold.h"

/* ---- self-documentation string (shown by  suthreshold --help) ---- */
char *sdoc[] = {
    " SUTHRESHOLD - Apply IQR-based amplitude thresholding",
    "                                                      ",
    " suthreshold < stdin > stdout [optional parameters]   ",
    "                                                      ",
    " Optional parameters:                                 ",
    "   scale=1.5   IQR multiplier for threshold bounds    ",
    "                                                      ",
    "   Samples outside the range                          ",
    "     [Q1 - scale*(Q3-Q1),  Q3 + scale*(Q3-Q1)]        ",
    "   are shrunk toward zero.                            ",
    "                                                      ",
    " Notes:                                               ",
    "   Use in seislet domain between forward/inverse      ",
    "   seislet transforms to suppress ground-roll.        ",
    "                                                      ",
    NULL    /* <-- must end with NULL */
};


int main(int argc, char **argv)
{
    float scale;    /* IQR multiplier                       */
    segy  tr;       /* one seismic trace (header + data)    */
    int   ns = 0;   /* number of samples (set on 1st trace) */

    /* --- SU boilerplate: always first two lines of main() --- */
    initargs(argc, argv);
    requestdoc(1);    /* 1 = program reads from stdin        */

    /* --- read parameters from command line --- */
    if (!getparfloat("scale", &scale)) scale = 1.5f;

    /* --- trace-by-trace processing loop --- */
    while (gettr(&tr)) {

        /*
         * Init once on the first trace.
         * Re-init only if trace length changes (rare but possible).
         */
        if ((int)tr.ns != ns) {
            if (ns > 0) threshold_close();
            ns = (int)tr.ns;
            threshold_init(ns, scale);
        }

        threshold_set(tr.data);   /* compute Q1/Q3 from this trace */
        threshold(tr.data);       /* apply threshold in-place       */

        puttr(&tr);               /* write modified trace to stdout */
    }

    if (ns > 0) threshold_close();

    return 0;
}
