#ifndef DIV2_H
#define DIV2_H
/*
 * div2.h  --  2D smooth division (regularized least-squares)
 */

#include <stdbool.h>

void div2_init(int n1, int n2, float f1, float f2,
               int niter1, bool gauss1, bool verb);
void div2_close(void);
void div2(float *num, float *den, float *rat);

#endif /* DIV2_H */
