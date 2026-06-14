#ifndef DIP2_H
#define DIP2_H
/*
 * dip2.h  --  2D dip estimation using plane-wave destruction
 */

#include <stdbool.h>

void dip2_init(int niter, int nx, int ny,
               float fx, float fy,
               bool sign1, bool gauss, bool verb);
void dip2_close(void);
void dip2(int niter, int nw, int nj, bool verb,
          float **u, float **p, bool **mask);

#endif /* DIP2_H */
