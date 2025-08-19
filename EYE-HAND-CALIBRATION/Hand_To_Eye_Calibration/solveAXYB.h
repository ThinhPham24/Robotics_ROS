

#ifndef SOLVEAXYB_H
#define SOLVEAXYB_H

// Include Files
#include "rtwtypes.h"
#include "coder_array.h"
#include <cstddef>
#include <cstdlib>

// Function Declarations
extern void solveAXYB(const coder::array<double, 3U> &A,
                      const coder::array<double, 3U> &B, int alpha,
                      int method, double X_data[], int X_size[2],
                      double Y_data[], int Y_size[2]);

#endif
//
// File trailer for solveAXYB.h
//
// [EOF]
//
