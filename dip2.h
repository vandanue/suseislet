#ifndef DIP2_H
#define DIP2_H
/*
 * dip2.h  --  2D dip estimation using plane-wave destruction
 *
 * Ported from Madagascar to SU.
 * STATUS: PENDING.
 *
 * dip2.c depends on div2.c, which needs a conjugate-gradient +
 * triangle-smoother implementation.  This will be added as
 * suconjgrad.c + sutriangle.c in the next step.
 *
 * NOTE — version mismatch to fix when you port dip2.c:
 *   Original call:  allpass2_init(nw, nj, n1, n2, p)      [5 args]
 *   allp2.c has:    allpass2_init(nw, nj, nx, ny, drift, pp) [6 args]
 *   Fix:  ap = allpass2_init(nw, nj, n1, n2, false, p);
 */

#include <stdbool.h>

void dip2_init(int niter, int nx, int ny,
               float fx, float fy,
               bool sign1, bool gauss, bool verb);
void dip2_close(void);
void dip2(int niter, int nw, int nj, bool verb,
          float **u, float **p, bool **mask);

#endif /* DIP2_H */
