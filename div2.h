#ifndef DIV2_H
#define DIV2_H
/*
 * div2.h  --  2D smooth division (regularized least-squares)
 *
 * STATUS: PENDING — needs conjugate gradient + triangle smoother.
 *
 * div2.c replaces the following RSF infrastructure:
 *   sf_triangle2_init / sf_triangle2_lop / sf_triangle2_close
 *   sf_conjgrad_init  / sf_conjgrad       / sf_conjgrad_close
 *   sf_weight_init    / sf_weight_lop
 *
 * Plan: implement sutriangle.c (triangle smoother) and
 *       suconjgrad.c (conjugate gradient) to replace these.
 *       Both are ~40–60 lines of standard C each.
 */

#include <stdbool.h>

void div2_init(int n1, int n2, float f1, float f2,
               int niter1, bool gauss1, bool verb);
void div2_close(void);
void div2(float *num, float *den, float *rat);

#endif /* DIV2_H */
