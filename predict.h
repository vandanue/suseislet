#ifndef PREDICT_H
#define PREDICT_H
/*
 * predict.h  --  Trace prediction with plane-wave destruction
 *
 * Ported from Madagascar to SU.
 * STATUS: predict.c is ported. Needs apfilt.c to link
 *         (via the pwd.c dependency).
 *
 * predict_init / predict_close : call once
 * predict_step                 : the core call used by seislet.c
 */

#include <stdbool.h>

void predict_init(int nx, int ny, float e, int nw, int k, bool two);
void predict_close(void);

/* One prediction step along the trace direction */
void predict_step(bool adj, bool forw,
                  float *trace, const float *pp);

/* One prediction step: trace1 → trace (different input/output) */
void predict1_step(bool forw, float *trace1,
                   const float *pp, float *trace);

/* Set the global dip field for predict_lop */
void predict_set(float **dip1);

/* Apply prediction as a linear operator over all traces */
void predict_lop(bool adj, bool add, int nx, int ny,
                 float *xx, float *yy);

#endif /* PREDICT_H */
