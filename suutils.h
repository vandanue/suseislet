#ifndef SUUTILS_H
#define SUUTILS_H
/*
 * suutils.h  --  Replacements for RSF utility functions
 *
 * Every ported Madagascar file should #include this header.
 * It replaces three things from rsf.h that appear everywhere:
 *
 *   SF_NINT(x)      round float to nearest int  (was an RSF macro)
 *   adjnull(...)    zero output arrays           (was sf_adjnull)
 */

#include <stdbool.h>

/* ------------------------------------------------------------------
 * SF_NINT  --  round to nearest integer
 *
 * RSF original: #define SF_NINT(x) ((int)((x)>0?(x)+.5:(x)-.5))
 * Used in allp2.c for the drift correction index.
 * ------------------------------------------------------------------ */
#define SF_NINT(x)  ((int)((x) < 0.0f ? (x) - 0.5f : (x) + 0.5f))

/* ------------------------------------------------------------------
 * adjnull  --  zero output arrays before accumulation
 *
 * RSF original: sf_adjnull(adj, add, nx, ny, x, y)
 *
 *   adj = true  → zero x (size nx)    (adjoint output)
 *   adj = false → zero y (size ny)    (forward output)
 *   add = true  → do nothing          (accumulate mode)
 * ------------------------------------------------------------------ */
void adjnull(bool adj, bool add, int nx, int ny, float *x, float *y);

#endif /* SUUTILS_H */
