#ifndef ALLP2_H
#define ALLP2_H
/*
 * allp2.h  --  2D all-pass plane-wave destruction filter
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
