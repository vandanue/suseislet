#ifndef PWD_H
#define PWD_H
/*
 * pwd.h  --  Plane-wave definition (banded matrix representation)
 *
 * Ported from Madagascar to SU.
 * STATUS: pwd.c is ported. Needs apfilt.c to link.
 *
 * pwd.c represents the plane-wave prediction filter as a
 * banded linear system. It is the numerical core of predict.c,
 * which in turn drives the seislet lifting scheme.
 */

#include <stdbool.h>

typedef struct Pwd *pwd;

pwd  pwd_init(int n1, int nw);
void pwd_close(pwd w);

/* Fill banded matrix (diag, offd) with PWD contributions */
void pwd_define(bool adj, pwd w, const float *pp,
                float *diag, float **offd);

/* Apply the PWD matrix as a linear operator */
void pwd_set(bool adj, pwd w, float *inp, float *out, float *tmp);

#endif /* PWD_H */
