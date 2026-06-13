#ifndef THRESHOLD_H
#define THRESHOLD_H
/*
 * threshold.h  --  IQR-based amplitude thresholding
 *
 * Ported from Madagascar sfthreshold to SU.
 * STATUS: COMPLETE. No missing dependencies.
 *
 * Typical usage (one dataset):
 *
 *   threshold_init(ns, 1.5f);    // allocate, set IQR scale
 *   threshold_set(data);         // compute Q1/Q3 from data
 *   threshold(data);             // apply threshold in-place
 *   threshold_close();           // free memory
 *
 * For processing many traces with the same ns, call init/close
 * only once and call set+threshold for each trace (more efficient).
 */

void threshold_init(int n1, float scale);
void threshold_set(const float *data);
void threshold_close(void);
void threshold(float *data);

#endif /* THRESHOLD_H */
