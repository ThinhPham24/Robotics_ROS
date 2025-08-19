

#ifndef XNRM2_H
#define XNRM2_H

// Include Files
#include "rtwtypes.h"
#include <cstddef>
#include <cstdlib>

// Function Declarations
namespace coder {
namespace internal {
namespace blas {
double b_xnrm2(int n, const double x[6], int ix0);

double c_xnrm2(int n, const double x[324], int ix0);

double d_xnrm2(int n, const double x[9], int ix0);

double xnrm2(int n, const double x[3]);

double xnrm2(const double x[3]);

double xnrm2(int n, const double x[36], int ix0);

} // namespace blas
} // namespace internal
} // namespace coder

#endif
//
// File trailer for xnrm2.h
//
// [EOF]
//
