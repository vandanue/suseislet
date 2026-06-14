/*
 * suthreshold.c  --  Seislet-domain coefficient thresholding
 *
 * In the seislet domain (output of suseislet forward):
 *
 *   Trace 0        = SMOOTH component   → ground roll concentrates here
 *   Traces 1..n2-1 = DETAIL components  → reflections spread here
 *
 * For ground-roll REMOVAL we want to suppress the smooth component
 * and pass the detail components through:
 *
 *   mode=0  MUTE smooth (default, ground-roll removal)
 *           → zero trace 0 entirely, keep all detail traces
 *           → inverse seislet gives: data with ground roll removed
 *
 *   mode=1  KEEP smooth only (ground-roll extraction)
 *           → zero all detail traces, keep trace 0
 *           → inverse seislet gives: the ground roll model
 *           → subtract from original to get clean data
 *
 *   mode=2  IQR shrinkage (original Madagascar-style, trace-by-trace)
 *           → shrinks large values, zeros typical values on each trace
 *           → controlled by scale= parameter
 *
 * USAGE (ground-roll removal):
 *   suseislet n2=N dip=dip.su < data.su > seislet.su
 *   suthreshold mode=0 < seislet.su > thresh.su
 *   suseislet n2=N dip=dip.su inv=1 < thresh.su > clean.su
 *
 * USAGE (ground-roll extraction then subtraction):
 *   suthreshold mode=1 < seislet.su > gr_seislet.su
 *   suseislet n2=N dip=dip.su inv=1 < gr_seislet.su > groundroll.su
 *   suop2 data.su groundroll.su op=diff > clean.su
 *
 * DEPENDENCIES: threshold.c (for mode=2), suutils.c
 */
 
#include "su.h"
#include "segy.h"
#include "threshold.h"
#include <string.h> /* memset */

char *sdoc[] = {
    " SUTHRESHOLD - Threshold seislet-domain coefficients              ",
    "                                                                    ",
    " suthreshold < stdin > stdout [options]                            ",
    "                                                                    ",
    " Optional parameters:                                              ",
    "   mode=0    0 = mute smooth component (ground-roll REMOVAL)       ",
    "             1 = keep smooth only (ground-roll EXTRACTION)         ",
    "             2 = IQR shrinkage on every trace (original method)    ",
    "   nsmooth=1 number of leading smooth traces to mute/keep          ",
    "             (mode 0 or 1 only; increase to mute more scales)      ",
    "   scale=1.5 IQR multiplier (mode=2 only)                          ",
    "                                                                    ",
    " Ground-roll removal workflow:                                      ",
    "   sudip n2=N < data.su > dip.su                                   ",
    "   suseislet n2=N dip=dip.su < data.su > seislet.su               ",
    "   suthreshold mode=0 < seislet.su > thresh.su                    ",
    "   suseislet n2=N dip=dip.su inv=1 < thresh.su > clean.su         ",
    "                                                                   ",
    " Author:                                                            ",
    "     Annora Vandanu                                                 ",
    "     Ayunda Aulia Valencia, Ph.D.                                   ",
    "                                                                   ",
    NULL};

/* ------------------------------------------------------------------ */

int main(int argc, char **argv) {
  int mode, nsmooth, ns = 0;
  float scale;
  segy tr;
  long traccount = 0;

  initargs(argc, argv);
  requestdoc(1);

  if (!getparint("mode", &mode))
    mode = 0;
  if (!getparint("nsmooth", &nsmooth))
    nsmooth = 1;
  if (!getparfloat("scale", &scale))
    scale = 1.5f;

  while (gettr(&tr)) {
    traccount++;
    ns = (int)tr.ns;

    if (mode == 0) {
      /*
       * MUTE SMOOTH: zero the first nsmooth traces (smooth component).
       * Ground roll concentrates here → zeroing removes it.
       * Detail traces (reflections) pass through unchanged.
       */
      if (traccount <= (long)nsmooth)
        memset(tr.data, 0, ns * sizeof(float));

    } else if (mode == 1) {
      /*
       * KEEP SMOOTH: zero all detail traces.
       * Leaves only the smooth component (ground roll model).
       * Inverse seislet gives ground roll; subtract from original.
       */
      if (traccount > (long)nsmooth)
        memset(tr.data, 0, ns * sizeof(float));

    } else {
      /*
       * IQR SHRINKAGE (mode=2): trace-by-trace IQR thresholding.
       * Original Madagascar approach. Shrinks large outliers,
       * zeros typical values. Try this if modes 0/1 are too blunt.
       */
      if (ns != (int)tr.ns) {
        if (ns > 0)
          threshold_close();
        ns = (int)tr.ns;
        threshold_init(ns, scale);
      }
      threshold_set(tr.data);
      threshold(tr.data);
    }

    puttr(&tr);
  }

  if (mode == 2 && ns > 0)
    threshold_close();

  return 0;
}
