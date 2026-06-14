#ifndef SUBAND_H
#define SUBAND_H
/*
 * suband.h  --  Banded symmetric matrix solver
 *
 * The matrix format (same as RSF):
 *   diag[i]    = A[i][i]        (main diagonal)
 *   offd[m][i] = A[i][i+m+1]   (upper off-diagonal m, 0-indexed)
 * For a symmetric matrix: A[i+m+1][i] = A[i][i+m+1]
 */

typedef struct SuBands *su_bands;

su_bands suband_init(int n, int nb);
void suband_define(su_bands slv, float *diag, float **offd);
void suband_solve(su_bands slv, float *rhs);
void suband_close(su_bands slv);

#endif /* SUBAND_H */
