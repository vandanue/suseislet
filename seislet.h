#ifndef SEISLET_H
#define SEISLET_H
/*
 * seislet.h  --  Seislet transform
 *
 * Ported from Madagascar sfseislet to SU.
 * STATUS: seislet.c is ported and ready.
 *         CANNOT LINK yet — needs predict.c (which needs pwd.c).
 *
 * ------------------------------------------------------------------
 * seislet_init()  --  call once before processing
 *
 *   n1    = number of time samples per trace
 *   n2    = number of traces  *** MUST be a power of 2 ***
 *   inv1  = false → forward transform
 *           true  → inverse transform
 *   unit1 = true  → apply orthonormal scaling weights
 *   eps   = regularization (typical: 0.01)
 *   order = accuracy order (1 = Haar-like, 2 = linear)
 *   type  = 'h' Haar
 *           'l' linear
 *           'b' biorthogonal (CDF 9/7)
 * ------------------------------------------------------------------
 */

#include <stdbool.h>

void seislet_init(int n1, int n2, bool inv1, bool unit1,
                  float eps, int order, char type);

void seislet_set(float **dip);   /* set local slope field dip[n2][n1] */
void seislet_close(void);

/* forward/inverse transform as a linear operator */
void seislet_lop(bool adj, bool add, int nx, int ny,
                 float *x, float *y);

/* destructor and constructor forms */
void seislet_destruct(bool adj, bool add, int nx, int ny,
                      float *x, float *y);
void seislet_construct(bool adj, bool add, int nx, int ny,
                       float *x, float *y);

#endif /* SEISLET_H */
