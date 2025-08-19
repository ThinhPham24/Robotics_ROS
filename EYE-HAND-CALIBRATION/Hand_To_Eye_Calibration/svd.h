

#ifndef SVD_H
#define SVD_H

// Include Files
#include "rtwtypes.h"
#include <cstddef>
#include <cstdlib>

// Function Declarations
namespace coder {
namespace internal {
void b_svd(const double A[36], double U[36], double s[6], double V[36]);

void c_svd(const double A[9], double U[9], double s[3], double V[9]);

} // namespace internal
} // namespace coder

#endif
//
// File trailer for svd.h
//
// [EOF]
//
