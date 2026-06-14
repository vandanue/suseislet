#ifndef THRESHOLD_H
#define THRESHOLD_H
/*
 * threshold.h  --  IQR-based amplitude thresholding
 */

void threshold_init(int n1, float scale);
void threshold_set(const float *data);
void threshold_close(void);
void threshold(float *data);

#endif /* THRESHOLD_H */
