#ifndef ALLP2_H
#define ALLP2_H
/*
 * allp2.h  --  2D all-pass plane-wave destruction filter
 *
 * Ported from Madagascar to SU.
 * STATUS: allp2.c is ported. Needs apfilt.c to link.
 *
 * NOTE on version mismatch (dip2.c vs allp2.c):
 *   Original dip2.c calls: allpass2_init(nw, nj, n1, n2, p)      [5 args]
 *   But allp2.c defines:   allpass2_init(nw, nj, nx, ny, drift, pp) [6 args]
 *   When you port dip2.c, fix the call to:
 *     ap = allpass2_init(nw, nj, n1, n2, false, p);
 */

#include <stdbool.h>

typedef struct Allpass2 *allpas2;

allpas2 allpass2_init(int nw, int nj, int nx, int ny,
                      bool drift, float **pp);
void    allpass2_close(allpas2 ap);
void    allpass22_init(allpas2 ap1);
void    allpass21_lop(bool adj, bool add, int n1, int n2,
                      float *xx, float *yy);
void    allpass21(bool der, const allpas2 ap,
                  float **xx, float **yy);

#endif /* ALLP2_H */
