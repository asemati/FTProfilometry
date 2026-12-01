/*
 * pixels = unpackCinePixels(bytes, bitsPerPixel)
 *
 * MEX helper for readCine. Unpacks the 10- and 12-bit packed formats of
 * Phantom .cine files (MSB first) into a uint16 column vector:
 *
 *   12-bit (biCompression 1024): 3 bytes per 2 pixels
 *   10-bit (biCompression 256):  5 bytes per 4 pixels
 *
 * The length of bytes must be a multiple of 3 or 5 respectively. 10-bit
 * values are returned as raw codes, before linearisation.
 *
 * Build:
 *   mex unpackCinePixels.c
 * With OpenMP:
 *   mex CFLAGS='$CFLAGS -fopenmp' LDFLAGS='$LDFLAGS -fopenmp' unpackCinePixels.c   (MinGW)
 *   mex COMPFLAGS='$COMPFLAGS /openmp' unpackCinePixels.c                          (MSVC)
 */

#include "mex.h"
#include <stdint.h>
#include <stddef.h>

static void unpack12(const uint8_t *in, uint16_t *out, ptrdiff_t nGroups)
{
    ptrdiff_t i;
#pragma omp parallel for schedule(static)
    for (i = 0; i < nGroups; i++) {
        const uint8_t *b = in + 3 * i;
        uint16_t *p = out + 2 * i;
        p[0] = (uint16_t)((b[0] << 4) | (b[1] >> 4));
        p[1] = (uint16_t)(((b[1] & 0x0F) << 8) | b[2]);
    }
}

static void unpack10(const uint8_t *in, uint16_t *out, ptrdiff_t nGroups)
{
    ptrdiff_t i;
#pragma omp parallel for schedule(static)
    for (i = 0; i < nGroups; i++) {
        const uint8_t *b = in + 5 * i;
        uint16_t *p = out + 4 * i;
        p[0] = (uint16_t)((b[0] << 2) | (b[1] >> 6));
        p[1] = (uint16_t)(((b[1] & 0x3F) << 4) | (b[2] >> 4));
        p[2] = (uint16_t)(((b[2] & 0x0F) << 6) | (b[3] >> 2));
        p[3] = (uint16_t)(((b[3] & 0x03) << 8) | b[4]);
    }
}

void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
    if (nrhs != 2) {
        mexErrMsgIdAndTxt("unpackCinePixels:nargin",
            "Usage: pixels = unpackCinePixels(bytes, bitsPerPixel)");
    }
    if (nlhs > 1) {
        mexErrMsgIdAndTxt("unpackCinePixels:nargout", "Only one output is returned.");
    }
    if (!mxIsUint8(prhs[0]) || mxIsComplex(prhs[0]) || mxIsSparse(prhs[0])) {
        mexErrMsgIdAndTxt("unpackCinePixels:bytesClass",
            "bytes must be a real, full uint8 array.");
    }
    if (!mxIsNumeric(prhs[1]) || mxGetNumberOfElements(prhs[1]) != 1 || mxIsComplex(prhs[1])) {
        mexErrMsgIdAndTxt("unpackCinePixels:bitsClass",
            "bitsPerPixel must be a real numeric scalar.");
    }

    double bitsPerPixel = mxGetScalar(prhs[1]);
    size_t nBytes = mxGetNumberOfElements(prhs[0]);
    size_t bytesPerGroup, pixelsPerGroup;

    if (bitsPerPixel == 12) {
        bytesPerGroup = 3;  pixelsPerGroup = 2;
    } else if (bitsPerPixel == 10) {
        bytesPerGroup = 5;  pixelsPerGroup = 4;
    } else {
        mexErrMsgIdAndTxt("unpackCinePixels:bitsValue",
            "bitsPerPixel must be 10 or 12 (got %g).", bitsPerPixel);
        return;
    }

    if (nBytes % bytesPerGroup != 0) {
        mexErrMsgIdAndTxt("unpackCinePixels:byteCount",
            "For %g-bit data the number of bytes must be a multiple of %u (got %llu).",
            bitsPerPixel, (unsigned)bytesPerGroup, (unsigned long long)nBytes);
    }

    size_t nGroups = nBytes / bytesPerGroup;
    plhs[0] = mxCreateNumericMatrix(nGroups * pixelsPerGroup, 1, mxUINT16_CLASS, mxREAL);
    if (nGroups == 0) {
        return;
    }

    const uint8_t *in = (const uint8_t *) mxGetData(prhs[0]);
    uint16_t *out = (uint16_t *) mxGetData(plhs[0]);

    if (bytesPerGroup == 3) {
        unpack12(in, out, (ptrdiff_t) nGroups);
    } else {
        unpack10(in, out, (ptrdiff_t) nGroups);
    }
}