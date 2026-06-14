#ifndef SEISLET_H
#define SEISLET_H
/*
 * seislet.h  --  Seislet transform
 */

#include <stdbool.h>

void seislet_init(int n1, int n2, bool inv1, bool unit1, float eps, int order,
                  char type);

void seislet_set(float **dip); /* set local slope field dip[n2][n1] */
void seislet_close(void);

/* forward/inverse transform as a linear operator */
void seislet_lop(bool adj, bool add, int nx, int ny, float *x, float *y);

/* destructor and constructor forms */
void seislet_destruct(bool adj, bool add, int nx, int ny, float *x, float *y);
void seislet_construct(bool adj, bool add, int nx, int ny, float *x, float *y);

#endif /* SEISLET_H */
