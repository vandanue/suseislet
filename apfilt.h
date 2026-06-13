#ifndef APFILT_H
#define APFILT_H
/*
 * apfilt.h  --  All-pass filter coefficients
 *
 * STATUS: STUB. You still need apfilt.c from Madagascar.
 *
 * apfilt.c computes Wilson all-pass filter coefficients for a
 * fractional sample shift. These are used in pwd.c and allp2.c
 * to implement the plane-wave prediction/destruction filter.
 *
 * TO FIND IT:
 *   find /path/to/madagascar -name "apfilt.c"
 *   (likely in user/fomel/ or system/seismic/)
 *
 * FUNCTIONS DECLARED HERE (implemented in apfilt.c):
 *   apfilt_init(nw)        - allocate filter of order nw
 *   apfilt_close()         - free memory
 *   passfilter(p, filter)  - compute coefficients for slope p
 *   aderfilter(p, filter)  - compute derivative of coefficients
 */

void apfilt_init(int nw);
void apfilt_close(void);
void passfilter(float p, float *filter);
void aderfilter(float p, float *filter);

#endif /* APFILT_H */
