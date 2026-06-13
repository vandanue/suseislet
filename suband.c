/*
 * suband.c  --  Banded symmetric matrix solver (LDL^T factorization)
 *
 * Replaces RSF's sf_banded_* functions for use in predict.c.
 * This is an original implementation written for the SU seislet project.
 *
 * ALGORITHM:
 *   Given symmetric banded matrix A (stored as diag + upper off-diagonals),
 *   computes A = L D L^T factorization, then solves A x = b in 3 steps:
 *     1. Forward substitution:  L  y = b  (unit lower triangular L)
 *     2. Diagonal scaling:      D  z = y
 *     3. Backward substitution: L^T x = z
 *
 * STORAGE CONVENTION (same as RSF sf_banded):
 *   diag[i]    = A[i][i]          main diagonal
 *   offd[m][i] = A[i][i+m+1]     m-th upper off-diagonal (m=0..nb-1)
 *   Symmetric: A[j][i] = A[i][j]
 *
 * After suband_define(), l[m][k] stores L[k+m+1][k] (the factorization).
 * The input diag[] and offd[] arrays are NOT modified.
 */

#include <stdlib.h>   /* malloc, free */
#include "su.h"       /* ealloc1float, ealloc2float, err */
#include "suband.h"

struct SuBands {
    int     n;     /* matrix size (n x n) */
    int     nb;    /* number of off-diagonals (upper bandwidth) */
    float  *d;     /* modified diagonal after LDL^T factorization */
    float **l;     /* off-diag factors: l[m][k] = L[k+m+1][k] */
};


/* ================================================================== */
su_bands suband_init(int n, int nb)
/*< allocate solver for n×n matrix with nb off-diagonals >*/
{
    su_bands slv;
    slv     = (su_bands) malloc(sizeof(*slv));
    if (!slv) err("suband_init: malloc failed");
    slv->n  = n;
    slv->nb = nb;
    slv->d  = ealloc1float(n);
    slv->l  = ealloc2float(n, nb);   /* float[nb][n] */
    return slv;
}


/* ================================================================== */
void suband_close(su_bands slv)
/*< free allocated storage >*/
{
    free(slv->d);
    free(slv->l[0]);
    free(slv->l);
    free(slv);
}


/* ================================================================== */
void suband_define(su_bands slv, float *diag, float **offd)
/*< factor A = L D L^T; diag and offd are NOT modified >*/
{
    int    k, m, j, jstart, jidx;
    int    n  = slv->n;
    int    nb = slv->nb;
    float *d  = slv->d;
    float **l = slv->l;
    float  lkj, s;

    /* --- Step 0: copy inputs into solver storage --- */
    for (k = 0; k < n; k++) d[k] = diag[k];
    for (m = 0; m < nb; m++)
        for (k = 0; k < n; k++) l[m][k] = offd[m][k];

    /* --- Step 1: LDL^T factorization ---
     *
     * For each column k:
     *   d[k]    ← A[k][k] - sum_{j<k} L[k][j]^2 * D[j]
     *   l[m][k] ← (A[k][k+m+1] - sum_{j<k} L[k][j]*D[j]*L[k+m+1][j]) / d[k]
     *
     * where L[i][j] = l[i-j-1][j]  (stored as m = i-j-1)
     */
    for (k = 0; k < n; k++) {

        /* Modify diagonal */
        jstart = k - nb;
        if (jstart < 0) jstart = 0;
        for (j = jstart; j < k; j++) {
            lkj   = l[k-j-1][j];        /* L[k][j] */
            d[k] -= lkj * lkj * d[j];
        }
        /* Guard against exactly-zero pivot (numerical safety) */
        if (d[k] == 0.0f) d[k] = 1.0e-20f;

        /* Compute off-diagonal factors L[k+m+1][k] for m=0..nb-1 */
        for (m = 0; m < nb && k+m+1 < n; m++) {
            s = l[m][k];                 /* initial: A[k][k+m+1] (symmetric) */
            for (j = jstart; j < k; j++) {
                jidx = k + m + 1 - j - 1;
                if (jidx < nb) {         /* L[k+m+1][j] within bandwidth? */
                    s -= l[jidx][j] * d[j] * l[k-j-1][j];
                }
            }
            l[m][k] = s / d[k];
        }
    }
}


/* ================================================================== */
void suband_solve(su_bands slv, float *rhs)
/*< solve A x = rhs in-place (rhs is overwritten with solution x) >*/
{
    int    k, m;
    int    n  = slv->n;
    int    nb = slv->nb;
    float *d  = slv->d;
    float **l = slv->l;

    /* --- Step 1: Forward substitution  L y = rhs ---
     * L is unit lower triangular: L[k+m+1][k] = l[m][k]
     */
    for (k = 0; k < n; k++) {
        for (m = 0; m < nb && k+m+1 < n; m++) {
            rhs[k+m+1] -= l[m][k] * rhs[k];
        }
    }

    /* --- Step 2: Diagonal scaling  D z = y --- */
    for (k = 0; k < n; k++) {
        rhs[k] /= d[k];
    }

    /* --- Step 3: Backward substitution  L^T x = z ---
     * L^T is unit upper triangular: L^T[k][k+m+1] = L[k+m+1][k] = l[m][k]
     */
    for (k = n-1; k >= 0; k--) {
        for (m = 0; m < nb && k+m+1 < n; m++) {
            rhs[k] -= l[m][k] * rhs[k+m+1];
        }
    }
}
