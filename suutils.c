/*
 * suutils.c  --  Replacements for RSF utility functions
 *
 * Ported from Madagascar RSF infrastructure to SU.
 * Compile alongside every ported Madagascar file.
 */

#include <stdbool.h>
#include "suutils.h"

/* ------------------------------------------------------------------
 * adjnull  --  zero output arrays before accumulation
 *
 * In RSF this is sf_adjnull() from rsf.h.
 * Called at the start of every linear operator (lop) function.
 *
 * Why it exists:
 *   Linear operators can be called with add=true (accumulate) or
 *   add=false (overwrite). When add=false we must zero the output
 *   first. This helper does that in one place.
 * ------------------------------------------------------------------ */
void adjnull(bool adj, bool add, int nx, int ny, float *x, float *y)
{
    int i;

    if (add) return;    /* accumulate mode: don't zero anything */

    if (adj) {
        /* adjoint: x is the output, zero it */
        for (i = 0; i < nx; i++) x[i] = 0.0f;
    } else {
        /* forward: y is the output, zero it */
        for (i = 0; i < ny; i++) y[i] = 0.0f;
    }
}
