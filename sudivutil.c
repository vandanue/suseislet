/*
 * sudivutil.c  --  Triangle smoother, weight operator, CGLS solver
 *
 * Replaces the RSF infrastructure (sf_triangle2_*, sf_weight_*,
 * sf_conjgrad_*) used inside div2.c.  Written from scratch; no
 * Madagascar source was used.
 *
 * ALGORITHM NOTES
 * ───────────────
 * Triangle smoother:
 *   Applied as two successive 1-D box filters, once along each
 *   spatial dimension (separable).  Box filters use cumulative
 *   sums for O(n) cost regardless of radius.
 *
 * CGLS (Paige & Saunders 1982):
 *   Minimises  ||A p − d||²  where A = W·S,
 *   W = diag(den)  (weight),  S = triangle smoother.
 *   Final model: x = S·p.
 */

#include <string.h>    /* memcpy   */
#include <stdlib.h>    /* free     */
#include <stdbool.h>

#include "su.h"        /* ealloc1float, warn  */
#include "suutils.h"   /* adjnull             */
#include "sudivutil.h"

/* ── module-level state ── */
static int          n1_g, n2_g;   /* data dimensions                  */
static int          r1_g, r2_g;   /* smoothing radii                  */
static int          cg_n;          /* total grid points (n1*n2)        */
static const float *wt;            /* weight vector (pointer to den)   */


/* ================================================================== */
/*  INTERNAL HELPERS                                                    */
/* ================================================================== */

static void box1d(const float *x, float *y, int n, int r)
/*
 * 1-D box filter of radius r.
 * y[i] = mean( x[ max(0,i-r) .. min(n-1,i+r) ] )
 * Uses cumulative sums: O(n) regardless of r.
 */
{
    int    i, lo, hi;
    float *cs = ealloc1float(n + 1);

    cs[0] = 0.0f;
    for (i = 0; i < n; i++) cs[i+1] = cs[i] + x[i];

    for (i = 0; i < n; i++) {
        lo = i - r;     if (lo < 0) lo = 0;
        hi = i + r + 1; if (hi > n) hi = n;
        y[i] = (cs[hi] - cs[lo]) / (float)(hi - lo);
    }
    free(cs);
}

static void triangle1d(const float *x, float *y, int n, int r)
/* 1-D triangle filter = two successive box filters */
{
    float *tmp = ealloc1float(n);
    box1d(x, tmp, n, r);   /* first box  */
    box1d(tmp, y,  n, r);  /* second box */
    free(tmp);
}

static void smooth2d(const float *in, float *out,
                     int n1, int n2, int r1, int r2)
/*
 * 2-D separable triangle smooth.
 * Data layout: in[i2*n1 + i1]  (trace i2, sample i1).
 * Step 1: smooth each trace along dim1 (samples).
 * Step 2: smooth each sample column along dim2 (traces).
 */
{
    int    i1, i2;
    float *buf  = ealloc1float(n1 * n2);   /* after dim-1 pass */
    float *col  = ealloc1float(n2);
    float *scol = ealloc1float(n2);

    /* pass 1 — along samples within each trace */
    for (i2 = 0; i2 < n2; i2++) {
        triangle1d(&in[i2*n1], &buf[i2*n1], n1, r1);
    }

    /* pass 2 — along traces for each sample position */
    for (i1 = 0; i1 < n1; i1++) {
        for (i2 = 0; i2 < n2; i2++) col[i2] = buf[i2*n1 + i1];
        triangle1d(col, scol, n2, r2);
        for (i2 = 0; i2 < n2; i2++) out[i2*n1 + i1] = scol[i2];
    }

    free(buf); free(col); free(scol);
}


/* ================================================================== */
/*  2-D TRIANGLE SMOOTHER  (replaces sf_triangle2_*)                   */
/* ================================================================== */

void sutriangle_init(int r1, int r2, int n1, int n2)
/*< store smoothing parameters; call before sutriangle_lop >*/
{
    r1_g = r1; r2_g = r2; n1_g = n1; n2_g = n2;
}

void sutriangle_close(void)
/*< nothing to free (all state is on the stack or via ealloc) >*/
{ }

void sutriangle_lop(bool adj, bool add, int nx, int ny,
                    float *x, float *y)
/*
 * Linear operator: y = S·x  (or x = S·y for adj).
 * S is symmetric (S = Sᵀ), so the same computation is used
 * for both the forward and adjoint directions; only which
 * array gets zeroed (via adjnull) differs.
 */
{
    int    i;
    float *in, *out, *tmp;

    adjnull(adj, add, nx, ny, x, y);
    in  = adj ? y : x;
    out = adj ? x : y;

    tmp = ealloc1float(nx);
    smooth2d(in, tmp, n1_g, n2_g, r1_g, r2_g);
    for (i = 0; i < nx; i++) out[i] += tmp[i];
    free(tmp);
}


/* ================================================================== */
/*  DIAGONAL WEIGHT OPERATOR  (replaces sf_weight_*)                   */
/* ================================================================== */

void suweight_init(const float *den)
/*< store pointer to denominator array used as diagonal weights >*/
{
    wt = den;
}

void suweight_lop(bool adj, bool add, int nx, int ny,
                  float *x, float *y)
/*
 * W = diag(wt): y = wt·x  (or x = wt·y for adj).
 * W is symmetric (Wᵀ = W), so forward and adjoint are identical.
 */
{
    int i;
    adjnull(adj, add, nx, ny, x, y);
    if (adj) { for (i = 0; i < nx; i++) x[i] += wt[i] * y[i]; }
    else     { for (i = 0; i < ny; i++) y[i] += wt[i] * x[i]; }
}


/* ================================================================== */
/*  CGLS SOLVER  (replaces sf_conjgrad_*)                              */
/*                                                                     */
/*  Minimises  ||W · S · p  −  d||²   w.r.t. p                       */
/*  Returns    x = S · p   (smooth model)                              */
/*                                                                     */
/*  A  = W · S   (forward operator)                                    */
/*  Aᵀ = S · W  (adjoint; both W and S are symmetric)                 */
/*                                                                     */
/*  CGLS iteration (Paige & Saunders 1982):                            */
/*    p₀ = 0,  r₀ = d,  g₀ = Aᵀr₀                                   */
/*    For k = 0 … niter−1:                                             */
/*      q     = A·gₖ                                                   */
/*      αₖ   = ||gₖ||² / ||q||²                                       */
/*      pₖ₊₁ = pₖ + αₖ·gₖ                                             */
/*      rₖ₊₁ = rₖ − αₖ·q                                              */
/*      gₖ₊₁ = Aᵀrₖ₊₁ + βₖ·gₖ,   βₖ = ||gₖ₊₁||²/||gₖ||²            */
/*    x = S·p_{niter}                                                   */
/* ================================================================== */

void sucg_init(int nm)
/*< set problem size (total grid points = n1*n2) >*/
{
    cg_n = nm;
}

void sucg_close(void)
/*< nothing to free >*/
{ }

void sucg(float *p, float *x, const float *num, int niter)
/*< CGLS solve; p and x are output, num is the right-hand side >*/
{
    int    i, k;
    float  alpha, beta, ss, ss_new, dq;
    float *r;     /* data-space residual        */
    float *g;     /* search direction (p-space) */
    float *sWr;   /* Aᵀ r  =  S·(W·r)          */
    float *WSg;   /* A  g  =  W·(S·g)          */
    float *tmp;   /* scratch                    */

    r   = ealloc1float(cg_n);
    g   = ealloc1float(cg_n);
    sWr = ealloc1float(cg_n);
    WSg = ealloc1float(cg_n);
    tmp = ealloc1float(cg_n);

    /* ── initialise: p = 0,  x = 0,  r = d ── */
    for (i = 0; i < cg_n; i++) {
        p[i] = 0.0f;
        x[i] = 0.0f;
        r[i] = num[i];
    }

    /* ── initial gradient g₀ = Aᵀr = S·(W·r) ── */
    for (i = 0; i < cg_n; i++) tmp[i] = wt[i] * r[i];    /* W·r  */
    smooth2d(tmp, sWr, n1_g, n2_g, r1_g, r2_g);            /* S·(W·r) */
    memcpy(g, sWr, cg_n * sizeof(float));

    /* ss = ||g₀||² */
    ss = 0.0f;
    for (i = 0; i < cg_n; i++) ss += sWr[i] * sWr[i];
    if (ss == 0.0f) goto done;   /* already at minimum, skip iterations */

    /* ── CGLS iterations ── */
    for (k = 0; k < niter; k++) {

        /* q = A·g = W·(S·g) */
        smooth2d(g, tmp, n1_g, n2_g, r1_g, r2_g);          /* S·g     */
        for (i = 0; i < cg_n; i++) WSg[i] = wt[i] * tmp[i]; /* W·(S·g) */

        /* αₖ = ss / ||q||² */
        dq = 0.0f;
        for (i = 0; i < cg_n; i++) dq += WSg[i] * WSg[i];
        if (dq == 0.0f) break;
        alpha = ss / dq;

        /* pₖ₊₁ = pₖ + α·gₖ */
        for (i = 0; i < cg_n; i++) p[i] += alpha * g[i];

        /* rₖ₊₁ = rₖ − α·q */
        for (i = 0; i < cg_n; i++) r[i] -= alpha * WSg[i];

        /* new gradient: Aᵀr = S·(W·r) */
        for (i = 0; i < cg_n; i++) tmp[i] = wt[i] * r[i]; /* W·r     */
        smooth2d(tmp, sWr, n1_g, n2_g, r1_g, r2_g);         /* S·(W·r) */

        /* ss_new = ||new gradient||² */
        ss_new = 0.0f;
        for (i = 0; i < cg_n; i++) ss_new += sWr[i] * sWr[i];

        /* βₖ,  update search direction */
        beta = (ss > 0.0f) ? ss_new / ss : 0.0f;
        for (i = 0; i < cg_n; i++) g[i] = sWr[i] + beta * g[i];
        ss = ss_new;
    }

done:
    /* ── x = S·p  (final smooth model) ── */
    smooth2d(p, x, n1_g, n2_g, r1_g, r2_g);

    free(r); free(g); free(sWr); free(WSg); free(tmp);
}
