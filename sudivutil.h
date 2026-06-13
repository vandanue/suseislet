#ifndef SUDIVUTIL_H
#define SUDIVUTIL_H
/*
 * sudivutil.h  --  Replacements for RSF infrastructure used in div2.c
 *
 * This file provides drop-in replacements for:
 *
 *   RSF function              → Our replacement
 *   ───────────────────────────────────────────
 *   sf_triangle2_init(r1,r2,n1,n2,1) → sutriangle_init(r1, r2, n1, n2)
 *   sf_triangle2_lop(...)    → sutriangle_lop(...)
 *   sf_triangle2_close()     → sutriangle_close()
 *
 *   sf_weight_init(den)      → suweight_init(den)
 *   sf_weight_lop(...)       → suweight_lop(...)
 *
 *   sf_conjgrad_init(n,...)  → sucg_init(n)
 *   sf_conjgrad(NULL,W,S,p,x,b,niter) → sucg(p, x, b, niter)
 *   sf_conjgrad_close()      → sucg_close()
 *
 * The CG solver (sucg) minimises  ||W · S · p  −  d||²
 * and returns  x = S · p   (the smooth solution).
 * W = diagonal weight matrix (set via suweight_init)
 * S = 2-D triangle smoother (set via sutriangle_init)
 */

#include <stdbool.h>

/* ---- 2-D triangle smoother ---- */
void sutriangle_init(int r1, int r2, int n1, int n2);
void sutriangle_lop (bool adj, bool add, int nx, int ny,
                     float *x, float *y);
void sutriangle_close(void);

/* ---- diagonal weight operator ---- */
void suweight_init(const float *den);
void suweight_lop (bool adj, bool add, int nx, int ny,
                   float *x, float *y);

/* ---- CGLS solver ---- */
void sucg_init (int nm);
void sucg      (float *p, float *x, const float *num, int niter);
void sucg_close(void);

#endif /* SUDIVUTIL_H */
